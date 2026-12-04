"""Transparent scores, directional chemistry, discrete experimentally anchored plans."""
import hashlib
import json
from copy import deepcopy
from pathlib import Path
from statistics import mean
from .schema import (AXES, AROMA, CORE, POSITIVE, NEGATIVE, TERPENES, number,
                     interval, unit_info, sample, validate_reference)
from .reference_sensory import add_bundled_sensory

ROOT = Path(__file__).resolve().parent

def load_json(path):
    with open(path, encoding="utf-8-sig") as f:
        return json.load(f)

def config(path=None):
    c = load_json(path or ROOT / "config.json")
    if set(c["weights"]) != set(CORE) or abs(sum(c["weights"].values())-1)>1e-8:
        raise ValueError("Overall 가중치의 합은 1, 항목은 7개여야 합니다.")
    for value in c["weights"].values():
        number(value, "weight", 0, 1)
    for a in (*CORE, "overall"):
        number(c["kpi"][a], a, 0, 100)
    aw = c["alcohol_weights"]
    if set(aw) != {"warmth","perceived_abv","bite","body","finish","temporal"} or abs(sum(aw.values())-1)>1e-8:
        raise ValueError("AlcoholLike 가중치를 확인하세요.")
    for v in aw.values():
        number(v, "alcohol weight", 0, 1)
    for v in c["stage_switch"].values():
        number(v, "stage threshold", 0, 100)
    for v in c["aroma_guard"].values():
        number(v, "aroma guard", 0)
    for v in c["burden_weights"].values():
        number(v, "burden weight", 0)
    number(c["min_ranking_axes"], "min_ranking_axes", 1, 15)
    return c

def database(path=None, allow_demo=False):
    default_path = ROOT / "data" / "references.json"
    selected_path = Path(path) if path else default_path
    db = load_json(selected_path)
    if selected_path.resolve() == default_path:
        add_bundled_sensory(db)
    # The correction goal is alcoholic beer. Historical NAB rows are left in
    # old saved files but excluded when importing a candidate database.
    db["targets"] = [r for r in db["targets"]
                     if not r["id"].startswith("nab_") and r["id"]!="dry_hopped_af"]
    ids = set()
    for index,r in enumerate(db["targets"]):
        r=validate_reference(r)
        db["targets"][index]=r
        if r["id"] in ids:
            raise ValueError("중복 reference id")
        ids.add(r["id"])
        for src in r.get("source_ids", []):
            if src not in db["sources"]:
                raise ValueError("Source map에 없는 출처: " + src)
        if r["data_status"] == "synthetic_demo" and not allow_demo:
            raise ValueError("synthetic_demo는 --allow-demo 옵션으로만 허용됩니다.")
    return db

def signature(data):
    data = sample(data)
    # Notes and labels never affect a physical response model.
    obj = {k:data.get(k) for k in ("sensory","physical","chemistry","temporal")}
    obj["chemistry"] = sorted(obj["chemistry"], key=lambda x:(x["layer"], x["compound"]))
    return hashlib.sha256(json.dumps(obj, sort_keys=True, ensure_ascii=False).encode()).hexdigest()

def gap(value, limits):
    lo, hi = limits
    if value < lo:
        return lo-value, "shortage"
    if value > hi:
        return hi-value, "excess"
    return 0., "within_range"

def chemistry_compare(data, target):
    observed = {(v["layer"],v["compound"]):v for v in data["chemistry"]}
    rows = []
    for layer in ("relative","absolute"):
        refs = target.get(layer, {})
        names = set(refs) | {name for lay,name in observed if lay == layer}
        for name in sorted(names):
            obs, ref = observed.get((layer,name)), refs.get(name)
            row = dict(compound=name,layer=layer,direction="unknown",score=None,
                       delta=None,relative_gap=None,reason="미측정 또는 reference 없음")
            rows.append(row)
            if not obs or not ref or interval(ref) is None or obs["status"] == "unknown":
                continue
            if layer == "relative" and obs.get("method_id") != ref.get("method_id"):
                row["reason"] = "Area% 분석법 불일치: 직접 비교 제외"
                continue
            out_unit, factor = unit_info(obs["unit"],layer)
            _, rf = unit_info(ref["unit"],layer)
            lo,hi = (x*rf for x in interval(ref))
            row.update(unit=out_unit,target_range=[lo,hi])
            if obs["status"] == "ND":
                row["reason"] = "ND: 0 대입 없음, LOD 구간으로만 방향 판단"
                lod = obs.get("lod")
                if lod is not None:
                    lod *= factor
                    row["observation_interval"] = [0,lod]
                    if lod <= lo and lo>0:
                        row["direction"] = "shortage"
                    elif lo == 0 and lod<=hi:
                        row["direction"] = "within_range"
                continue
            value = obs["value"]*factor
            delta,direction = gap(value,(lo,hi))
            # Bounded symmetric relative distance, including an actual measured zero.
            score = 100 if not delta else 100*(min(value,value+delta)/max(value,value+delta))
            row.update(direction=direction,score=score,delta=delta,value=value,reason="비교 가능한 측정값",
                       relative_gap=abs(delta)/max(value,value+delta) if delta else 0.)
    return rows

def temporal_score(current, target):
    if not current or not target:
        return None
    times = current.get("seconds")
    if times != target.get("seconds") or not isinstance(times,list) or len(times)<3:
        return None
    if any(number(t,"time",0)>=number(u,"time",0) for t,u in zip(times,times[1:])):
        raise ValueError("Temporal 시간은 증가해야 합니다.")
    a,b = current.get("intensity",[]), target.get("intensity",[])
    if len(a)!=len(times) or len(b)!=len(times):
        raise ValueError("Temporal 시간과 강도 길이가 다릅니다.")
    return mean(100-10*abs(number(x,"intensity",0,10)-number(y,"intensity",0,10)) for x,y in zip(a,b))

def evaluate(data, target, cfg):
    per_axis, gaps = {}, {}
    for a in AXES:
        obs = data["sensory"][a]
        limits = interval(target.get("sensory",{}).get(a), True)
        if obs["status"] == "measured" and limits is not None:
            delta,direction = gap(obs["value"],limits)
            per_axis[a] = 100-abs(delta)*10
            gaps[a] = dict(direction=direction,delta=delta,value=obs["value"],target_range=list(limits))
        else:
            per_axis[a] = None
            gaps[a] = dict(direction="unknown",delta=None)
    def complete(keys):
        vals = [per_axis[k] for k in keys]
        return mean(vals) if all(v is not None for v in vals) else None
    core = {k:per_axis[k] for k in CORE if k not in {"aroma","balance"}}
    core["aroma"] = complete(AROMA)
    core["balance"] = complete(("sweetness","bitterness"))
    component_bounds = {}
    for k in CORE:
        keys = AROMA if k=="aroma" else ("sweetness","bitterness") if k=="balance" else (k,)
        vals = [per_axis[a] for a in keys]
        component_bounds[k] = (sum(v or 0 for v in vals)/len(vals),
                               sum(100 if v is None else v for v in vals)/len(vals))
    overall = sum(cfg["weights"][k]*core[k] for k in CORE) if all(v is not None for v in core.values()) else None
    bounds = [sum(cfg["weights"][k]*component_bounds[k][i] for k in CORE) for i in (0,1)]
    kpi = dict(cfg["kpi"], **target.get("kpi_overrides",{}))
    for k,v in kpi.items():
        number(v,"KPI "+k,0,100)
    passes = {k:None if core[k] is None else core[k]>=kpi[k] for k in CORE}
    chems = chemistry_compare(data,target)
    layers = {}
    for layer in ("relative","absolute"):
        valid = [r["score"] for r in chems if r["layer"]==layer and r["score"] is not None]
        layers[layer] = dict(similarity=mean(valid) if valid else None,
                             distance=1-mean(valid)/100 if valid else None,n=len(valid))
    def module(names, suppression=False):
        known = [r for r in chems if r["compound"] in names and r["score"] is not None]
        # Keep absolute and relative modules separate as well.
        return {layer: mean([100 if suppression and r["direction"]!="excess" else r["score"]
                            for r in known if r["layer"]==layer])
                if any(r["layer"]==layer for r in known) else None for layer in ("relative","absolute")}
    positive,negative = module(POSITIVE),module(NEGATIVE,True)
    stage = {}
    ss = cfg["stage_switch"]
    for layer in ("relative","absolute"):
        p,n = positive[layer],negative[layer]
        stage[layer] = ("positive_recovery" if p is not None and p<ss["positive_below"] else
                        "negative_suppression" if p is not None and n is not None and p>=ss["positive_recovered"] and n<ss["negative_below"] else
                        "balanced" if p is not None and n is not None else "needs_measurement")
    temp = temporal_score(data.get("temporal"),target.get("temporal"))
    alcohol_components = {k:core[k] for k in cfg["alcohol_weights"] if k!="temporal"}
    alcohol_components["temporal"] = temp
    known = {k:v for k,v in alcohol_components.items() if v is not None}
    aw = cfg["alcohol_weights"]
    alcohol = sum(aw[k]*v for k,v in known.items())/sum(aw[k] for k in known) if known else None
    known_axes = [v for v in per_axis.values() if v is not None]
    return dict(axis_similarity=per_axis,core_similarity=core,overall=overall,overall_bounds=bounds,
                available_axis_similarity=mean(known_axes) if known_axes else None,
                sensory_distance=1-mean(known_axes)/100 if known_axes else None,
                coverage=len(known_axes)/15,known_axes=len(known_axes),gaps=gaps,passes=passes,
                all_kpi_pass=overall is not None and overall>=kpi["overall"] and all(passes.values()),
                chemistry=chems,chemical_layers=layers,positive_aroma=positive,negative_suppression=negative,
                stage=stage,alcohol_like=alcohol,alcohol_like_complete=len(known)==6,
                alcohol_components=alcohol_components,
                alcohol_note="동일 축의 target 유사도 복합지표; Temporal 미측정 시 부분 지표. 실제 ABV나 취기 예측 아님.")

METHODS = {
 "balance":("단맛·쓴맛 balance 소규모 조정",1,1,"원액을 분할해 단맛/쓴맛 조건을 하나씩 바꾸고 재시음. 잔당·IBU도 함께 확인.","과한 단맛·쓴맛 또는 저장 중 재발효","원액 블렌딩 또는 다른 target 검토"),
 "negative":("aldehyde / worty 저감 공정 비교",2,3,"용존산소·열이력·보관조건을 점검하고 저감 공정 전후를 비교. 원인 성분 확인 후 선택.","긍정 향 손실·공정 부담","원료/산소 관리 또는 masking 관능시험 (농도 저감으로 계산하지 않음)"),
 "positive":("ester / higher alcohol 선택 복원",2,3,"부족한 성분을 확인한 뒤 허용 원료의 선택 향 보정 또는 발효·회수 조건을 소규모 비교.","용제취·다른 향 과다·실제 에탄올 증가 가능","선택 향 회수 또는 원액 블렌딩"),
 "hop":("selective hop rebalance",2,3,"부족한 성분만 겨냥한 분획/블렌딩 조건 시험. 총 홉 투입량 증가로 대신하지 않음.","과다 테르펜·풀향·쓴맛","과다 성분 저감 또는 목표 변경"),
 "body":("mouthfeel 미세 조정",1,2,"밀도·점도·잔당을 확인하며 소규모 mouthfeel 조건을 비교.","과한 점도·단맛 변화","블렌딩 또는 유지"),
 "warmth":("향을 보존하는 alcohol-like 감각 시험",3,4,"CO2·pH·Body를 기록한 대조군과 실험군에서 15축 및 시간별 감각을 측정. 외삽하지 않음.","화끈거림·매운맛·향 손상; alcohol-like와 같지 않음","현재 수준 유지 또는 낮은 감각 강도의 target"),
 "finish":("여운/자극감 공정 조건 비교",2,2,"탄산·산도·여운을 함께 재시음하며 원액의 장점을 보존.","자극 과다·여운 악화","현재 조건 유지"),
 "profile":("향 프로필 선택 조정",2,3,"부족/과다 향의 원인을 먼저 확인하고 원료·공정·블렌딩을 분할 시험.","향 균형 붕괴","원액 특징에 가까운 target"),
}

def proposals(ev):
    selected = {}
    mapping = {**{a:"profile" for a in AROMA}, "fruity":"positive","floral":"positive",
               "hoppy":"hop","worty":"negative","body":"body","warmth":"warmth","perceived_abv":"warmth",
               "sweetness":"balance","bitterness":"balance","bite":"finish","finish":"finish"}
    for axis,g in ev["gaps"].items():
        if g["direction"] not in {"unknown","within_range"}:
            group=mapping[axis]
            if (group=="positive" and g["direction"]=="excess") or (axis=="worty" and g["direction"]=="shortage"):
                group="profile"
            selected.setdefault(group, []).append(dict(axis=axis,**g))
    for row in ev["chemistry"]:
        if row["direction"] in {"unknown","within_range"}:
            continue
        group = ("negative" if row["direction"]=="excess" and row["compound"] in NEGATIVE else
                 "hop" if row["compound"] in TERPENES|{"Citronellol","Geraniol"} else
                 "positive" if row["direction"]=="shortage" and row["compound"] in POSITIVE else "profile")
        selected.setdefault(group,[]).append(dict(row))
    actions=[]
    for group,changes in selected.items():
        name,cost,difficulty,method,risk,alternative=METHODS[group]
        actions.append(dict(id=group,name=name,changes=changes,why="target 범위를 벗어난 측정 항목만 선택 보정",
                            relative_amount="changes의 delta = 목표 범위까지의 차이. 원료 투입량/달성 가능한 변화가 아님.",
                            method=method,cost_index=cost,difficulty_index=difficulty,
                            side_effects=risk,regulatory_status="unknown: 관할·원료·공정·실제 ABV 별도 확인",
                            fallback=alternative,status="needs_calibration",expected_similarity=None,
                            expected_axis_similarity=None,expected_overall=None,
                            cost_provenance="설계상 1–5 상대 분류; 실제 비용 견적/측정 아님"))
    stage = set(ev["stage"].values())
    priority={"balance":0,"negative":1,"positive":2,"hop":3,"body":4,"finish":5,"profile":6,"warmth":7}
    if "negative_suppression" in stage:
        priority["negative"]=-2
    elif "positive_recovery" in stage:
        priority["positive"]=-2
    actions.sort(key=lambda x:(priority[x["id"]],x["difficulty_index"]))
    blockers=[]
    excess=[r["compound"] for r in ev["chemistry"] if r["compound"] in TERPENES and r["direction"]=="excess"]
    if excess:
        blockers.append("일반 dry hopping 차단: 과다 "+", ".join(sorted(set(excess))))
    else:
        blockers.append("일반 dry hopping 자동 실행 안 함: 영향 성분의 부족 방향과 실험 효과 확인 필요")
    return actions,blockers

def guard(base, previous, after, cfg, warming=False):
    if warming and (not base["alcohol_like_complete"] or not after["alcohol_like_complete"]):
        return "needs_calibration: Temporal을 포함한 AlcoholLike 데이터 부족"
    a0,a1,ap=(v["core_similarity"]["aroma"] for v in (base,after,previous))
    if warming and any(v is None for v in (a0,a1,ap)):
        return "needs_calibration: Aroma 8축 미완성"
    if a0 is not None and a1 is not None:
        g=cfg["aroma_guard"]
        if a0-a1>g["max_total_loss_pp"]+1e-9:
            return "Aroma-preserving alcohol sensation optimum: 최대 향 손실 도달"
        gain = None if after["alcohol_like"] is None or previous["alcohol_like"] is None else after["alcohol_like"]-previous["alcohol_like"]
        if warming and ap-a1>g["min_marginal_loss_pp"] and gain is not None and gain<(ap-a1)*g["gain_loss_ratio"]:
            return "Aroma-preserving alcohol sensation optimum: 한계 향 손실 > alcohol-like 이득"
    if after["overall"] is not None and previous["overall"] is not None and after["overall"]+1e-9<previous["overall"]:
        return "Overall similarity 감소"
    for k,passed in base["passes"].items():
        if passed and after["passes"][k] is False:
            return "원액의 KPI 통과 장점 훼손: "+k
    return None

def directional_guard(before, after, ev, actions):
    lookup={(r["layer"],r["compound"]):r for r in ev["chemistry"]}
    b={(r["layer"],r["compound"]):r for r in before["chemistry"]}
    a={(r["layer"],r["compound"]):r for r in after["chemistry"]}
    if set(a)!=set(b) or any(a[k]["status"]!=b[k]["status"] for k in b):
        return "실험 전후 화학 측정 범위/상태 불일치"
    for key,pre in b.items():
        post=a.get(key)
        if pre["status"]!="measured" or not post or post["status"]!="measured":
            continue
        if key[0]=="relative" and pre.get("method_id")!=post.get("method_id"):
            return "실험 전후 Area% 분석법 불일치"
        _,f=unit_info(pre["unit"],key[0]); _,pf=unit_info(post["unit"],key[0])
        diff=post["value"]*pf-pre["value"]*f
        row=lookup.get(key)
        if abs(diff)<1e-10:
            continue
        if not row or row["direction"]=="unknown":
            return "변경 성분의 target 방향성 unknown: "+key[1]
        expected="shortage" if diff>0 else "excess"
        if row["direction"]!=expected:
            return "성분 방향성 차단: "+key[1]
        dest=post["value"]*pf
        lo,hi=row["target_range"]
        if (diff>0 and dest>hi+1e-9) or (diff<0 and dest<lo-1e-9):
            return "성분 overshoot 차단: "+key[1]
    for action in actions:
        if action.get("kind")=="dry_hopping":
            for name in TERPENES:
                rows=[r for r in ev["chemistry"] if r["compound"]==name]
                if not rows or any(r["direction"]!="shortage" for r in rows):
                    return "일반 dry hopping 차단: "+name
    return None

def stage_guard(previous, after):
    for layer in ("relative","absolute"):
        if previous["stage"][layer]!="negative_suppression":
            continue
        p0,p1=previous["positive_aroma"][layer],after["positive_aroma"][layer]
        n0,n1=previous["negative_suppression"][layer],after["negative_suppression"][layer]
        if None not in (p0,p1,n0,n1) and p1>p0+1e-9 and n1<=n0+1e-9:
            return "stage_switch: positive 단독 추가 중단, off-flavour/과다 향 저감 전략을 우선 탐색"
    return None

def burden(metadata, cfg):
    result={}
    for key in cfg["burden_weights"]:
        result[key]=number(metadata.get(key),key,0)
    if result["stages"] != int(result["stages"]):
        raise ValueError("stages는 정수여야 합니다.")
    return result,sum(result[k]*cfg["burden_weights"][k] for k in result)

def tier(ev, improvement_possible=False):
    if ev["overall"] is None:
        return None
    if ev["all_kpi_pass"]:
        return 1
    if ev["overall"]>=80 and improvement_possible:
        return 2
    if ev["overall"]>=75:
        return 3
    return 4

def plan_target(data, target, cfg, experiments):
    base=evaluate(data,target,cfg)
    actions,blockers=proposals(base)
    zero={k:0. for k in cfg["burden_weights"]}
    baseline=dict(id="unchanged",evaluation=base,burden=zero,burden_score=0.,actions=[],source="actual input")
    viable=[baseline]; audit=[]; curves=[]
    for series in experiments:
        sid=str(series.get("id","unnamed"))
        if series.get("base_signature")!=signature(data):
            audit.append(dict(id=sid,status="excluded",reason="원액/화학/물성/시간곡선이 교정 실험과 다름"));continue
        if series.get("data_status")!="measured_reference" or not series.get("source"):
            audit.append(dict(id=sid,status="excluded",reason="측정 실험과 출처 필요"));continue
        if not isinstance(series.get("points"),list):
            raise ValueError("실험 points 목록이 필요합니다.")
        points=sorted(series["points"],key=lambda x:number(x["relative_level"],"relative_level",0,1))
        levels=[p["relative_level"] for p in points]
        if len(set(levels))!=len(levels):
            raise ValueError("중복 relative_level")
        previous=base
        curve=[]
        for point in points:
            pid=sid+":"+str(point["relative_level"])
            after=sample(point["sample"])
            # Changes must be measured, never generated by unknown-to-zero imputation.
            if any(after["sensory"][a]["status"]!=data["sensory"][a]["status"] for a in AXES):
                reason="실험 전후 관능 측정 범위 불일치"
            else:
                reason=None
            declared=point.get("actions",[])
            if not declared:
                reason="실험 공정/actions 설명 없음"
            elif any(a.get("regulatory_status")!="user_confirmed_allowed" for a in declared):
                reason="규제 상태 미확인: 자동 채택 보류"
            if reason is None:
                reason=directional_guard(data,after,base,declared)
            ev=evaluate(after,target,cfg)
            if reason is None:
                reason=stage_guard(previous,ev)
            warming=any(after["sensory"][k]["value"]!=data["sensory"][k]["value"] for k in ("warmth","perceived_abv"))
            if reason is None:
                reason=guard(base,previous,ev,cfg,warming)
            entry=dict(id=pid,level=point["relative_level"],evaluation=ev,status="rejected" if reason else "accepted",reason=reason)
            curve.append(entry)
            if reason:
                audit.append(entry)
                # A stopped dose series cannot skip a bad dose and resume higher.
                break
            detail,total=burden(point.get("burden",{}),cfg)
            viable.append(dict(id=pid,evaluation=ev,burden=detail,burden_score=total,
                               actions=declared,source=series["source"],relative_level=point["relative_level"]))
            previous=ev
        curves.append(dict(id=sid,points=curve))
    # Two genuinely separate decisions. Feasible paths first; among infeasible paths,
    # do not call zero-change baseline the easiest way to an unmet target.
    feasible=[p for p in viable if p["evaluation"]["all_kpi_pass"]]
    scored=[p for p in viable if p["evaluation"]["overall"] is not None]
    if feasible:
        ease=min(feasible,key=lambda p:p["burden_score"])
    elif scored:
        ease=max(scored,key=lambda p:(p["evaluation"]["overall"],-p["burden_score"]))
    else:
        ease=baseline
    product=max(scored,key=lambda p:(p["evaluation"]["all_kpi_pass"],p["evaluation"]["overall"],-p["burden_score"])) if scored else baseline
    frontier=[]
    for p in viable:
        e=p["evaluation"]; a=e["core_similarity"]["aroma"]; al=e["alcohol_like"]
        if a is None or al is None:
            continue
        dominated=any(q["evaluation"]["core_similarity"]["aroma"] is not None
                      and q["evaluation"]["alcohol_like"] is not None
                      and q["evaluation"]["core_similarity"]["aroma"]>=a
                      and q["evaluation"]["alcohol_like"]>=al
                      and (q["evaluation"]["core_similarity"]["aroma"]>a or q["evaluation"]["alcohol_like"]>al) for q in viable)
        if not dominated:
            frontier.append(p["id"])
    stop=("관측된 실험 후보 내 Pareto 탐색 완료; 전역 최적/미시험 고농도 효과는 알 수 없음" if len(viable)>1 else
          "needs_calibration: 보정 전후 실험 자료 없음 또는 현재 원액에 적용 가능한 후보 없음")
    if base["all_kpi_pass"] and product["id"]=="unchanged":
        stop="현재 입력에서 관능 KPI 충족. 추가 보정을 채택하지 않고 원액의 장점을 보존합니다. 실제 제품 검증은 별도입니다."
    return dict(id=target["id"],name=target["name"],data_status=target["data_status"],
                source_ids=target.get("source_ids",[]),evidence_notes=target.get("evidence_notes",[]),
                baseline=base,ease_plan=ease,product_plan=product,
                tier=tier(product["evaluation"],bool(actions)),proposals=actions,blockers=blockers,
                audit=audit,dose_curves=curves,pareto_plan_ids=frontier,stop_reason=stop,
                correction_summary={
                    "sensory_gap_points":sum(abs(g["delta"]) for g in base["gaps"].values() if g["delta"] is not None),
                    "candidate_stages":len(actions),
                    "cost_estimate":None,"manufacturing_difficulty":None,
                    "side_effect_risk":None,"regulatory_uncertainty":"unknown",
                    "aroma_damage_risk":None,
                    "note":"목표까지의 관측 gap 및 후보 수. 달성 가능한 보정량/실제 공정 수/견적이 아님; 실험 경로의 burden은 별도."},
                predicted_final_similarity=product["evaluation"]["overall"] if product["id"]!="unchanged" else None,
                prediction_status="measured_scenario_only" if product["id"]!="unchanged" else "needs_calibration")

def oav_report(data, db):
    rows=[]
    for obs in data["chemistry"]:
        if obs["layer"]!="absolute":
            continue
        for t in db.get("thresholds",[]):
            if obs["compound"]!=t["compound"]:
                continue
            value=None; reason="ND/unknown, 0으로 대입하지 않음"
            if obs.get("matrix")!=t["matrix"] or obs.get("route","orthonasal")!=t["route"]:
                reason="matrix/감각 경로 불일치 또는 미입력"
            elif obs["status"]=="measured":
                _,f=unit_info(obs["unit"],"absolute");_,tf=unit_info(t["unit"],"absolute")
                threshold=number(t["value"],"threshold",0)
                if threshold<=0:
                    raise ValueError("threshold > 0 required")
                value=obs["value"]*f/(threshold*tf); reason="동일 명칭/이성질체·matrix의 문헌 역치로 계산; 관능 영향 확정 아님"
            rows.append(dict(compound=obs["compound"],oav=value,reason=reason,threshold=t))
    return rows

def analyze(raw, db=None, cfg=None, experiments=None):
    data=sample(raw); cfg=cfg or config(); db=db or database()
    results=[plan_target(data,validate_reference(t),cfg,experiments or []) for t in db["targets"]]
    # Common axes prevent a target scored on one easy axis outranking a complete one.
    comparable=[r for r in results if r["baseline"]["known_axes"]>=cfg["min_ranking_axes"]]
    common=set(AXES)
    for r in comparable:
        common &= {a for a,v in r["baseline"]["axis_similarity"].items() if v is not None}
    if not comparable or len(common)<cfg["min_ranking_axes"]:
        common=set()
    for r in results:
        r["common_axis_similarity"]=mean(r["baseline"]["axis_similarity"][a] for a in common) if common and r in comparable else None
    complete=[r for r in results if r["ease_plan"]["evaluation"]["overall"] is not None and r["data_status"]!="synthetic_demo"]
    complete.sort(key=lambda r:(not r["ease_plan"]["evaluation"]["all_kpi_pass"],r["ease_plan"]["burden_score"],
                                -r["ease_plan"]["evaluation"]["overall"],r["name"]))
    partial=sorted((r for r in comparable if r not in complete and r["common_axis_similarity"] is not None
                    and r["data_status"]!="synthetic_demo"),key=lambda r:(-r["common_axis_similarity"],r["name"]))
    ease=complete or partial
    product=sorted((r for r in complete if r["tier"] in {1,2}),key=lambda r:(r["tier"],-r["product_plan"]["evaluation"]["overall"],r["product_plan"]["burden_score"],r["name"]))
    final=next((r["id"] for r in product if r["tier"]==1),None)
    return dict(project="nabp 1.01",schema_version=1,input=data,config=cfg,targets=results,
                reference_snapshot=deepcopy(db),
                ease_rank=[r["id"] for r in ease],ease_basis="calibrated_or_unchanged_complete" if complete else "partial_common_sensory_only",
                product_potential_rank=[r["id"] for r in product],final_product_recommendation=final,
                common_ranking_axes=sorted(common),oav=oav_report(data,db),
                warnings=["유사도 %는 이 프로그램의 거리 점수이며 블라인드 구분불가 확률/제품 성공 확률이 아닙니다.",
                          "unknown/ND를 0으로 대체하지 않습니다. Overall은 15축이 모두 비교 가능해야 계산됩니다.",
                          "Area%는 동일 method_id만 비교. 상대 fingerprint와 절대정량 점수는 합치지 않습니다.",
                          "실험되지 않은 보정의 최종 점수·투입량은 needs_calibration입니다.",
                          "문헌 1–9 → 0–10 변환과 소규모 제품 평균 범위는 탐색용입니다. 실제 패널 검증이 필요합니다."])
