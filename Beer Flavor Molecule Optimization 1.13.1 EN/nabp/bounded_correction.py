"""Choose a tested process level while keeping taste and ethanol constraints."""
from math import isclose
from statistics import mean

from . import DISPLAY_NAME
from .aroma import compare_vectors, concentration_bounds, project, ratio_score, read_sample
from .schema import number


PROTECTED_FAMILIES = {"stale","sulfur","solvent","vinegar","cherry_nut"}
IMPROVEMENT_FLOOR = .05
TARGET_GAIN_PP = 10.0
EPS = 1e-8


def same_sample(left,right):
    if left["abv"]!=right["abv"] or left["rows"].keys()!=right["rows"].keys():
        return False
    for key,row in left["rows"].items():
        other=right["rows"][key]
        if row["status"]!=other["status"]:
            return False
        for field in ("value","lod","threshold_ug_l"):
            a,b=row.get(field),other.get(field)
            if a!=b and (a is None or b is None or not isclose(a,b,rel_tol=1e-12,abs_tol=1e-12)):
                return False
    return True


def check_control(control, entered):
    if control["abv"] is None or control["abv"]!=entered["abv"] or control["rows"].keys()!=entered["rows"].keys():
        raise ValueError("The control ABV or compound panel differs from the base sample.")
    for key,row in entered["rows"].items():
        other=control["rows"][key]
        if other["status"]!=row["status"] or other.get("threshold_ug_l")!=row.get("threshold_ug_l"):
            raise ValueError("The control measurement status or threshold differs from the base sample.")
        if row["status"]=="measured" and abs(other["value"]-row["value"])>max(1e-6,.05*row["value"]):
            raise ValueError("The control concentration is outside the 5% comparison tolerance.")
        if row["status"]=="ND" and other.get("lod")!=row.get("lod"):
            raise ValueError("The control non-detect limit differs from the base sample.")


def check_taste(trial):
    before,after=trial["taste_before"],trial["taste_after"]
    for key in ("balance","body","harshness","off_flavour"):
        low=number(before.get(key),key,0,10)
        high=number(after.get(key),key,0,10)
        decline=(low-high) if key in {"balance","body"} else (high-low)
        if decline>EPS:
            label={"balance":"Flavor balance declined.","body":"Body declined.","harshness":"Harshness increased.","off_flavour":"Off-flavor increased."}
            raise ValueError(label[key])


def scenario_score(vector, goal, index):
    paired=[(profile[index],goal[family][index]) for family,profile in vector.items()]
    return ratio_score(sum(min(a,b) for a,b in paired),sum(max(a,b) for a,b in paired))


def score_trial(trial,entered,shared,target,common):
    control=read_sample(trial["before"],abv=trial.get("abv_before"))
    treated=read_sample(trial["after"],abv=trial.get("abv_after"))
    check_control(control,entered)
    if treated["abv"] is None or treated["abv"]>control["abv"]:
        raise ValueError("Treated ABV is missing or exceeds the control ABV.")
    if treated["rows"].keys()!=control["rows"].keys():
        raise ValueError("The treated compound panel differs from the control.")
    check_taste(trial)
    for key,row in control["rows"].items():
        changed=treated["rows"][key]
        if changed["status"]!=row["status"] or changed.get("threshold_ug_l")!=row.get("threshold_ug_l"):
            raise ValueError("Measurement status or threshold differs between control and treatment.")
        if row["status"]=="ND" and changed.get("lod")!=row.get("lod"):
            raise ValueError("Non-detect limits differ between control and treatment.")
    full_before=project(control,common=common)["families"]
    full_after=project(treated,common=common)["families"]
    protected=PROTECTED_FAMILIES&full_before.keys()
    if any(after>before+EPS for family in protected
           for before,after in zip(full_before[family],full_after[family])):
        raise ValueError("A modeled off-flavor aroma family increased.")
    b=project(control,shared,common=common)["families"]
    a=project(treated,shared,common=common)["families"]
    goal=target["projection"]["families"]
    gap_reduction={key:abs(b[key][1]-goal[key][1])-abs(a[key][1]-goal[key][1]) for key in goal}
    if any(change<-EPS for change in gap_reduction.values()):
        raise ValueError("At least one aroma family moves farther from the reference.")
    before=compare_vectors(b,goal)
    after=compare_vectors(a,goal)
    if before is None or after is None or after["score"]-before["score"]<IMPROVEMENT_FLOOR:
        raise ValueError("Aroma fit did not improve enough over the control.")
    # Compare control and treatment under the same end of each input range.
    edge_gains=[]
    for index in (0,2):
        earlier,later=scenario_score(b,goal,index),scenario_score(a,goal,index)
        if earlier is None or later is None or later<earlier-EPS:
            raise ValueError("Aroma fit declines in a threshold or non-detect sensitivity scenario.")
        edge_gains.append(later-earlier)
    changes={}
    for key,row in control["rows"].items():
        changed=treated["rows"][key]
        if concentration_bounds(row) is not None and row["status"]=="measured":
            changes[key]=(row["value"],changed["value"])
    burden=sum(abs(end-start)/max(start,end,1) for start,end in changes.values())
    return dict(before=before["score"],after=after["score"],changes=changes,gap_reduction=gap_reduction,
                burden=burden,edge_gain=min(edge_gains),abv_after=treated["abv"])


def treatment_record(candidate):
    treatment=candidate.get("treatment")
    if not isinstance(treatment,dict) or treatment.get("jointly_applied") is not True:
        raise ValueError("Confirm that the documented treatment conditions were tested together.")
    details={}
    for key in ("method","conditions"):
        value=treatment.get(key)
        if not isinstance(value,str) or not value.strip():
            raise ValueError("Provide the treatment method and the conditions applied together.")
        details[key]=value.strip()
    return details


def choose_plans(plans, goal_score):
    highest=min(plans,key=lambda p:(-p["after"],p["burden"],-p["worst_batch_delta"],p["name"]))
    reaching_goal=[p for p in plans if p["after"]>=goal_score-EPS]
    selected=min(reaching_goal,key=lambda p:(p["burden"],len(p["changes"]),-p["after"],p["name"])) if reaching_goal else highest
    order=sorted(plans,key=lambda p:(p["burden"],-p["after"],p["name"]))
    frontier=[]
    for plan in order:
        if not frontier or plan["after"]>frontier[-1]["after"]+EPS:
            frontier.append(plan)
    return selected,highest,frontier


def bounded_plan(result,target,data=None):
    response=dict(project=DISPLAY_NAME,plan=None,notes=[],kind="needs_trials",
                  frontier=[],valid_count=0,tested_count=0)
    if not target:
        return response
    baseline=target["score"]
    goal_score=min(100.,baseline+TARGET_GAIN_PP)
    response.update(requested_gain_pp=TARGET_GAIN_PP,goal_score=goal_score,
                    ceiling_gain_pp=100.-baseline,shortfall_pp=goal_score-baseline,
                    goal_reached=baseline>=goal_score-EPS)
    if not data:
        return response
    try:
        if not isinstance(data,dict) or data.get("dataset_kind") not in {"synthetic_demo","measured_trials"}:
            raise ValueError("Check the trial data type.")
        kind=data["dataset_kind"]
        if (kind=="synthetic_demo")!=(result["mode"]=="synthetic_demo"):
            raise ValueError("Match simulated trials to a simulated sample and measured trials to measured input.")
        flags=data["review"]
        if not flags.get("source") or not all(flags.get(key) is True for key in
                                              ("paired_blind","same_recipe","operator_reviewed")):
            raise ValueError("Provide the trial source and confirm the recipe, blind pairing, and process review.")
        entered=result["sample"]
        if entered["abv"] is None:
            raise ValueError("Enter the base ABV to use trial data.")
        expected=read_sample(data["sample"],abv=data.get("abv"))
        if not same_sample(entered,expected):
            raise ValueError("The trial data must match the entered concentrations and ABV.")
        candidates=data["candidates"]
        if not isinstance(candidates,list) or not candidates:
            raise ValueError("Provide a list of measured treatments.")
    except (KeyError,TypeError,AttributeError,ValueError) as exc:
        response["notes"].append(str(exc))
        return response
    response["kind"]=kind
    response["tested_count"]=len(candidates)
    trials_passed=[]
    for candidate in candidates:
        label=candidate.get("name","Treatment") if isinstance(candidate,dict) else "Treatment"
        try:
            label=str(label)
            treatment=treatment_record(candidate)
            trials=candidate["trials"]
            if not isinstance(trials,list):
                raise ValueError("Provide a list of independent trial replicates.")
            unique={str(item["batch"]).strip() if item["batch"] is not None else "" for item in trials}
            if "" in unique or len(unique)!=len(trials) or len(unique)<3:
                raise ValueError("Provide at least three trials with distinct batch IDs.")
            common=result["matrix_mode"]=="common_threshold"
            evaluated=[score_trial(t,entered,result["common_panel"],target,common) for t in trials]
            after=mean(t["after"] for t in evaluated)
            if after<=target["score"]+IMPROVEMENT_FLOOR:
                raise ValueError("Mean improvement over the current input is below the required minimum.")
            gains=[t["after"]-t["before"] for t in evaluated]
            chemistry={}
            for key in evaluated[0]["changes"]:
                avg_before=mean(t["changes"][key][0] for t in evaluated)
                avg_after=mean(t["changes"][key][1] for t in evaluated)
                chemistry[key]=dict(compound=entered["rows"][key]["name"],before=avg_before,
                                    after=avg_after,delta=avg_after-avg_before,status="measured",unit="ug/L")
            for key,row in entered["rows"].items():
                if row["status"]=="ND" and row.get("lod") is not None:
                    chemistry[key]=dict(compound=row["name"],before=None,after=None,delta=None,
                                        status="ND",lod=row["lod"],unit="ug/L")
            changes=[row for row in chemistry.values() if row["delta"] is not None and abs(row["delta"])>EPS]
            consistent=[]
            for key in evaluated[0]["changes"]:
                shifts=[t["changes"][key][1]-t["changes"][key][0] for t in evaluated]
                if min(shifts)>EPS or max(shifts)<-EPS:
                    consistent.append(chemistry[key]["compound"])
            gaps={key:mean(t["gap_reduction"][key] for t in evaluated) for key in evaluated[0]["gap_reduction"]}
            trials_passed.append(dict(name=label,source=flags["source"],n=len(unique),treatment=treatment,
                                      before=target["score"],after=after,
                                      delta=after-target["score"],worst_batch_delta=min(gains),
                                      max_batch_delta=max(gains),worst_sensitivity_delta=min(t["edge_gain"] for t in evaluated),
                                      min_after=min(t["after"] for t in evaluated),
                                      max_after=max(t["after"] for t in evaluated),
                                      mean_abv_after=mean(t["abv_after"] for t in evaluated),
                                      burden=max(t["burden"] for t in evaluated),changes=changes,measurements=chemistry,
                                      consistent_changes=consistent,
                                      improved_families=[k for k in sorted(gaps,key=gaps.get,reverse=True) if gaps[k]>EPS],
                                      evidence=kind))
        except (ValueError,TypeError,AttributeError,KeyError) as exc:
            response["notes"].append(f"{label} · {exc}")
    if trials_passed:
        plan,highest,frontier=choose_plans(trials_passed,goal_score)
        response.update(plan=plan,best_tested_score=highest["after"],
                        frontier=frontier,valid_count=len(trials_passed),
                        shortfall_pp=max(0.,goal_score-plan["after"]),
                        goal_reached=plan["after"]>=goal_score-EPS)
    return response
