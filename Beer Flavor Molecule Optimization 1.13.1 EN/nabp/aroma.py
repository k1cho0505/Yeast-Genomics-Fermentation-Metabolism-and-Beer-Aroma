"""Screen beer aromas using concentration, threshold ranges and aroma families."""
import json
import math
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from statistics import mean

from . import DISPLAY_NAME
from .chem_workbench import CHEM_HEADERS, compound_key, numeric_cell, table_rows, unit_and_layer
from .schema import measurement, number, unit_info


FAMILIES = {"fruit":"Fruit", "floral":"Floral", "hop":"Hop and herb", "citrus":"Citrus",
            "cherry_nut":"Cherry and almond", "wort":"Wort and malt", "sulfur":"Sulfur and cooked vegetables",
            "butter":"Butter", "spice":"Spice and smoke", "caramel":"Caramel and vanilla",
            "vinegar":"Vinegar", "solvent":"Solvent-like", "stale":"Oxidized and stale"}
ALIASES = {"phenethyl alcohol":"2-Phenylethanol", "phenylethanol":"2-Phenylethanol",
           "ethyl caproate":"Ethyl hexanoate", "ethyl isobutyrate":"Ethyl methylpropanoate",
           "ethyl isovalerate":"Ethyl 3-methylbutanoate", "ethyl 2-methylbutyrate":"Ethyl 2-methylbutanoate",
           "2,3-butanedione":"Diacetyl", "2-methoxy-4-vinylphenol":"4-Vinylguaiacol",
           "2-methoxyphenol":"Guaiacol", "benzeneacetaldehyde":"Phenylacetaldehyde",
           "dms":"Dimethyl sulfide", "β-myrcene":"Myrcene", "beta-myrcene":"Myrcene",
           "β-citronellol":"Citronellol", "beta-citronellol":"Citronellol",
           "n-propanol":"1-Propanol", "propan-1-ol":"1-Propanol", "isobutyl alcohol":"Isobutanol",
           "3-methyl-1-butanol":"Isoamyl alcohol", "3-methylbutanol":"Isoamyl alcohol",
           "phenethyl acetate":"2-Phenylethyl acetate", "phenylethyl acetate":"2-Phenylethyl acetate",
           "dimethyl sulphide":"Dimethyl sulfide",
           "ethanol":"ethanol", "에탄올":"ethanol", "ethyl alcohol":"ethanol", "abv":"ethanol"}
INPUT_HEADERS = dict(CHEM_HEADERS, **{"감지역치":"threshold_ug_l"})
LIMIT = 1e9  # µg/L; prevents non-physical overflow; ethanol is handled separately.


def key_for(value):
    key = compound_key(value)
    return compound_key(ALIASES.get(key, key))


@lru_cache(maxsize=1)
def catalog():
    path = Path(__file__).parent / "data" / "aroma_catalog.json"
    with path.open(encoding="utf-8") as f:
        book = json.load(f)
    rows = {key_for(name): dict(name=name, descriptor=descriptor, weights=weights, thresholds=thresholds)
            for name, descriptor, weights, thresholds in book["compound_rows"]}
    return book,rows


def optional_abv(value):
    if isinstance(value,str):
        value=numeric_cell(value.strip())
    return None if value in (None,"") else number(value,"ABV (v/v%)",0,100)


def read_sample(text, default_unit="ug/L", abv=None):
    abv = optional_abv(abv)
    seen=set()
    rows={}
    for line,row in table_rows(text, INPUT_HEADERS, {"compound","value"}):
        try:
            name = row["compound"]
            if not name:
                raise ValueError("A compound name is missing.")
            key=key_for(name)
            if key in seen:
                raise ValueError(f"Duplicate compound: {name}")
            seen.add(key)
            cell=row["value"]
            unit=row.get("unit") or default_unit
            if key=="ethanol":
                if unit.replace(" ","").casefold() not in {"%","v/v%","%v/v","abv"}:
                    raise ValueError("Enter ethanol as % v/v or use the ABV field.")
                if row.get("status","").casefold() not in {"","measured"} or cell.casefold() in {"nd","미검출","unknown","미측정",""}:
                    continue
                result=optional_abv(cell)
                if abv is not None and abv!=result:
                    raise ValueError("The ethanol row and ABV field disagree.")
                abv=result
                continue
            unit,layer=unit_and_layer(unit)
            if layer!="absolute":
                raise ValueError("Aroma estimates require concentrations in mg/L or µg/L.")
            _,factor=unit_info(unit,layer)
            status_map={"nd":"ND","미검출":"ND","unknown":"unknown","미측정":"unknown","모름":"unknown","":"unknown"}
            lod=row.get("lod","")
            if cell.startswith("<"):
                inferred="ND"
                inline=number(numeric_cell(cell[1:].strip()),"LOD",1e-12)
                if lod and inline!=number(numeric_cell(lod),"LOD",1e-12):
                    raise ValueError("The upper bound does not match the detection limit.")
                lod=str(inline)
                value=None
            else:
                inferred=status_map.get(cell.casefold(),"measured")
                value=numeric_cell(cell) if inferred=="measured" else None
            declared=row.get("status","").casefold()
            if declared and status_map.get(declared,declared)!=inferred:
                raise ValueError("The value conflicts with the measurement status.")
            item=measurement(dict(status=inferred,value=value),name)
            if item["value"] is not None:
                item["value"]=number(item["value"]*factor,name,0,LIMIT)
            if lod:
                item["lod"]=number(number(numeric_cell(lod),"LOD",1e-12)*factor,"LOD",1e-12,LIMIT)
            threshold=row.get("threshold_ug_l","")
            if threshold:
                item["threshold_ug_l"]=number(numeric_cell(threshold),"User-supplied detection threshold",1e-12,LIMIT)
            rows[key]=dict(item,name=name)
        except ValueError as exc:
            raise ValueError(f"Row {line}: {exc}") from exc
    if not rows:
        raise ValueError("Enter aroma compound concentrations.")
    matrix="unknown" if abv is None else "low" if abv<=.5 else "beer"
    return dict(rows=rows,abv=abv,matrix=matrix)


def reference_beers(method="SBSE"):
    source=catalog()[0]["reference_panel"]
    lod=source["lod"][method]
    index=2 if method=="SBSE" else 3
    beers=[]
    for item in source["beers"]:
        key,name=item[:2]
        rows={}
        for compound, concentration, limit in zip(source["compounds"],item[index],lod):
            rows[key_for(compound)]=dict(name=compound,status="ND" if concentration is None else "measured",
                                         value=None if concentration is None else concentration*1000,lod=limit*1000)
        beers.append(dict(id=key,name=name,rows=rows,abv=None,matrix="beer",method=method,
                          source=source["source"]))
    return beers


def concentration_bounds(row):
    if row["status"]=="measured":
        return row["value"],row["value"]
    if row["status"]=="ND" and row.get("lod") is not None:
        return 0.,row["lod"]
    return None


def available(sample):
    registered=catalog()[1]
    return {key for key,row in sample["rows"].items() if key in registered and concentration_bounds(row) is not None}


def select_threshold(compound, row, matrix, common):
    if override:=row.get("threshold_ug_l"):
        return override,override,"user_threshold",False
    sources=compound["thresholds"]
    if not common and matrix in sources:
        return (*sources[matrix],False)
    if common:
        threshold=sources.get("beer") or sources["low"]
        return (*threshold,False)
    # If both matrices are documented but ABV is unknown, span both.
    if matrix=="unknown" and len(sources)>1:
        return (min(t[0] for t in sources.values()),max(t[1] for t in sources.values()),
                "+".join(t[2] for t in sources.values()),True)
    return (*(sources.get("beer") or sources["low"]),True)


def intensity(total):
    log=math.log1p(total)
    return 10*log/(log+math.log(10))


def direct_ethanol(abv):
    if abv is None:
        return None
    reference=catalog()[0]["ethanol"]
    mg_l=abv*10000*reference["density_g_ml"]
    activity=mg_l/reference["threshold_mg_L"]
    return dict(abv=abv,concentration_mg_l=mg_l,oav=activity,index=intensity(activity),
                threshold_mg_l=reference["threshold_mg_L"],source=reference["threshold_source"])


def project(sample, panel=None, *, common=False):
    registered=catalog()[1]
    panel=sorted(available(sample) if panel is None else panel)
    pool=defaultdict(lambda:[0.,0.,0.])
    detail=[]
    for key in panel:
        row=sample["rows"][key]
        compound=registered[key]
        cmin,cmax=concentration_bounds(row)
        tmin,tmax,source,transfer=select_threshold(compound,row,sample["matrix"],common)
        oav=(cmin/tmax,(cmin+cmax)/2/math.sqrt(tmin*tmax),cmax/tmin)
        for family,share in compound["weights"].items():
            for i,value in enumerate(oav):
                pool[family][i]+=value*share
        detail.append(dict(compound=compound["name"],concentration=[cmin,cmax],
                           threshold=[tmin,tmax],oav=list(oav),threshold_source=source,transfer=transfer,
                           aroma=compound["descriptor"],families=compound["weights"],status=row["status"]))
    return dict(families={key:[intensity(v) for v in amounts] for key,amounts in pool.items()}, compounds=detail)


def ratio_score(numerator,denominator):
    return None if denominator==0 else min(100.,100*numerator/denominator)


def compare_vectors(left,right):
    if set(left)!=set(right):
        raise ValueError("Aroma comparison requires a shared compound panel.")
    # A weighted Jaccard-style similarity keeps both aroma shape and strength.
    pairs=[(left[k],right[k]) for k in left]
    point=ratio_score(sum(min(l[1],r[1]) for l,r in pairs),sum(max(l[1],r[1]) for l,r in pairs))
    if point is None:
        return None
    floor=ratio_score(sum(min(l[0],r[0]) for l,r in pairs),sum(max(l[2],r[2]) for l,r in pairs))
    ceiling=ratio_score(sum(min(l[2],r[2]) for l,r in pairs),sum(max(l[0],r[0]) for l,r in pairs))
    return dict(score=point,range=[floor,100. if ceiling is None else ceiling])


def evaluate_candidates(sample, targets, *, common=False, minimum_compounds=2):
    sample_keys=available(sample)
    panel=sample_keys.intersection(*(available(item) for item in targets)) if targets else set()
    sample_shared=project(sample,panel,common=common)
    ranks=[]
    if len(panel)>=minimum_compounds and len(sample_shared["families"])>=2:
        for beer in targets:
            vector=project(beer,panel,common=common)
            score=compare_vectors(sample_shared["families"],vector["families"])
            if score is not None:
                sample_ethanol=direct_ethanol(sample["abv"])
                target_ethanol=direct_ethanol(beer["abv"])
                combined=None
                if sample_ethanol is not None and target_ethanol is not None:
                    left=dict(sample_shared["families"],ethanol=[sample_ethanol["index"]]*3)
                    right=dict(vector["families"],ethanol=[target_ethanol["index"]]*3)
                    combined=compare_vectors(left,right)
                ranks.append(dict(id=beer["id"],name=beer["name"],**score,projection=vector,
                                  abv=beer["abv"],matrix=beer["matrix"],source=beer.get("source","user"),
                                  ethanol=target_ethanol,including_ethanol=combined))
    ranks.sort(key=lambda item:(-item["score"],item["id"]))
    return sorted(panel),sample_shared,ranks


def aroma_result(sample_text, target_text="", *, abv=None,target_abv=None,default_unit="ug/L",
                 common=False,demo=False, references=None, minimum_compounds=2):
    sample=read_sample(sample_text,default_unit,abv)
    if target_text.strip():
        target=read_sample(target_text,default_unit,target_abv)
        if target["abv"]==0:
            raise ValueError("Use an alcoholic beer as the reference.")
        targets=[dict(target,id="user",name="User-selected reference beer")]
    else:
        targets=reference_beers() if references is None else references
    panel,shared,ranks=evaluate_candidates(sample,targets,common=common,minimum_compounds=minimum_compounds)
    full=project(sample,common=common)
    usable=available(sample)
    registered=catalog()[1]
    unresolved=[r["name"] for k,r in sample["rows"].items() if k not in usable]
    unregistered=[r["name"] for k,r in sample["rows"].items() if k not in registered]
    comparable_notes=list(shared["families"])
    stability="Ranking unavailable"
    if ranks:
        top,*others=ranks
        stability=("Candidate score ranges overlap" if any(top["range"][0]<=other["range"][1] for other in others)
                   else "The top rank holds across the checked range" if others else "One user-selected reference")
    return {
        "project":DISPLAY_NAME,"schema_version":1,"mode":"synthetic_demo" if demo else "user_data",
        "matrix_mode":"common_threshold" if common else "matrix_proxy",
        "sample":sample,"ethanol":direct_ethanol(sample["abv"]),"full_projection":full,
        "shared_projection":shared,"ranked_targets":ranks,
        "common_panel":panel,"common_families":comparable_notes,"rank_stability":stability,
        "unresolved":unresolved,"unregistered":unregistered,"known_count":len(usable),
        "missing_shared":[r["name"] for k,r in sample["rows"].items() if k in usable and k not in panel],
        "transfer_count":sum(row["transfer"] for row in full["compounds"]),
        "human_accuracy":"not_validated"
    }
