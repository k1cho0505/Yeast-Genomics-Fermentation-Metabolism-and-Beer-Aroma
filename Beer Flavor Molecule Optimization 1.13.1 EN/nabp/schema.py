"""Strict missingness and independent reference layers. Standard library only."""
import math
from copy import deepcopy
from statistics import mean, stdev, median

AXES = {
    "fruity": ("Fruity", "바나나·사과·배·열대과일 등 발효성 과일향"),
    "floral": ("Floral", "꽃향"),
    "hoppy": ("Hoppy", "홉·시트러스·허브·수지 향"),
    "malty": ("Malty", "곡물·빵·맥아 향"),
    "roasted": ("Roasted", "구운 곡물·커피·초콜릿 향"),
    "worty": ("Worty", "생맥즙·삶은 곡물·꿀·덜 발효된 느낌"),
    "spicy": ("Spicy", "정향·후추 등 향신료 향"),
    "sour_funky": ("Sour / Funky", "시큼한 향·야생발효 향 (신맛 점수와 다름)"),
    "body": ("Body", "입안에서 느껴지는 무게·충실함"),
    "warmth": ("Warmth", "입안과 목의 알코올성 온감"),
    "bite": ("Bite", "탄산·산미·삼차신경 자극"),
    "sweetness": ("Sweetness", "단맛 강도"),
    "bitterness": ("Bitterness", "쓴맛 강도"),
    "finish": ("Finish", "삼킨 뒤 남는 풍미의 지속 강도"),
    "perceived_abv": ("Perceived ABV", "술처럼 느껴지는 강도 0–10 (실제 알코올 % 아님)"),
}
AROMA = tuple(AXES)[:8]
CORE = ("aroma", "body", "warmth", "bite", "finish", "balance", "perceived_abv")
STATES = {"synthetic_demo", "literature_partial", "measured_reference", "unknown"}
POSITIVE = {"Isoamyl acetate", "Ethyl hexanoate", "Ethyl octanoate",
            "2-Phenylethyl acetate", "2-Phenylethanol", "Isoamyl alcohol"}
NEGATIVE = {"Hexanal", "Benzaldehyde", "Furfural", "5-Methylfurfural",
            "Limonene", "Linalool", "Myrcene"}
TERPENES = {"Limonene", "Linalool", "Myrcene"}
ALIASES = {
    "3-methylbutan-1-ol": "Isoamyl alcohol", "3-methyl-1-butanol": "Isoamyl alcohol",
    "3-methylbutyl acetate": "Isoamyl acetate", "2-phenylethanol": "2-Phenylethanol",
    "3,7-dimethylocta-1,6-dien-3-ol": "Linalool",
}
for _name in POSITIVE | NEGATIVE | {"Citronellol", "Geraniol", "(R)-Linalool"}:
    ALIASES[_name.casefold()] = _name

def number(value, label, low=None, high=None):
    if isinstance(value, bool):
        raise ValueError(f"{label}: A Boolean is not a number.")
    try:
        result = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{label}: Enter a number.") from None
    if not math.isfinite(result) or (low is not None and result < low) or (high is not None and result > high):
        raise ValueError(f"{label}: Value is outside the allowed range ({low}–{high}).")
    return result

def measurement(value, label="", sensory=False):
    if value is None or (isinstance(value, str) and value.strip().casefold() in {"unknown", "모르겠음"}):
        return {"status": "unknown", "value": None}
    if not isinstance(value, dict):
        return {"status": "measured", "value": number(value, label, 0, 10 if sensory else None)}
    obj = deepcopy(value)
    state = obj.get("status")
    if state not in {"measured", "ND", "unknown"}:
        raise ValueError(f"{label}: Status must be measured, ND, or unknown.")
    if state == "measured":
        obj["value"] = number(obj.get("value"), label, 0, 10 if sensory else None)
    else:
        if obj.get("value") is not None:
            raise ValueError(f"{label}: {state} cannot have a numeric value.")
        obj["value"] = None
        if state == "ND":
            if sensory:
                raise ValueError(f"{label}: Sensory scores must be unknown or between 0 and 10.")
            if obj.get("lod") is not None:
                obj["lod"] = number(obj["lod"], label + " LOD", 0)
                if obj["lod"] == 0:
                    raise ValueError("The detection limit for an ND result must be greater than zero.")
    return obj

def sensory_values(raw, require_explicit=True):
    if not isinstance(raw, dict):
        raise ValueError("sensory는 항목별 객체여야 합니다.")
    extra = set(raw) - set(AXES)
    if extra:
        raise ValueError("알 수 없는 관능축: " + ", ".join(sorted(extra)))
    if require_explicit and set(raw) != set(AXES):
        raise ValueError("15개 항목에 점수 또는 unknown을 명시해 주세요.")
    return {a: measurement(raw.get(a), a, sensory=True) for a in AXES}

def unit_info(unit, layer):
    unit = str(unit).replace("μ", "u").replace("µ", "u").strip()
    if layer == "relative" and unit == "Area%":
        return "Area%", 1.
    if layer == "absolute" and unit in {"mg/L", "ug/L"}:
        return "ug/L", 1000. if unit == "mg/L" else 1.
    raise ValueError(f"{layer}: Unit {unit!r} is unsupported for this measurement. Area% and absolute concentrations use separate scales.")

def chemistry_values(raw):
    if not isinstance(raw, list):
        raise ValueError("chemistry는 성분 객체의 목록이어야 합니다.")
    out, seen = [], set()
    for item in raw:
        if not isinstance(item, dict):
            raise ValueError("각 성분은 객체여야 합니다.")
        obj = measurement(item, str(item.get("compound", "")))
        name = str(obj.get("compound", "")).strip()
        if not name:
            raise ValueError("성분명이 필요합니다.")
        obj["compound"] = ALIASES.get(name.casefold(), name)
        layer = obj.get("layer")
        unit_info(obj.get("unit"), layer)
        key = (layer, obj["compound"])
        if key in seen:
            raise ValueError("같은 레이어의 중복 성분: " + obj["compound"])
        seen.add(key)
        if layer == "relative" and obj["value"] is not None and obj["value"] > 100:
            raise ValueError("Area%는 100을 넘을 수 없습니다.")
        if layer == "relative" and not obj.get("method_id"):
            raise ValueError("Area%에는 method_id가 필요합니다 (분석법이 다르면 직접 비교하지 않음).")
        out.append(obj)
    return out

def sample(raw):
    if not isinstance(raw, dict) or raw.get("tasting_confirmed") is not True:
        raise ValueError("직접 시음한 값을 입력했는지 확인해 주세요.")
    data = deepcopy(raw)
    data["sensory"] = sensory_values(data.get("sensory", {}))
    if not any(x["status"] == "measured" for x in data["sensory"].values()):
        raise ValueError("모두 unknown이면 비교할 수 없습니다. 최소 한 항목을 평가해 주세요.")
    data["chemistry"] = chemistry_values(data.get("chemistry", []))
    physical = {}
    for key, val in data.get("physical", {}).items():
        physical[key] = measurement(val, key)
        if key == "ph" and physical[key]["value"] is not None and physical[key]["value"] > 14:
            raise ValueError("pH는 0–14 범위입니다.")
    data["physical"] = physical
    if data.get("temporal") is not None:
        data["temporal"] = temporal_values(data["temporal"])
    data["name"] = str(data.get("name") or "nabp 1.01")
    data["note"] = str(data.get("note", ""))
    return data

def temporal_values(raw):
    if not isinstance(raw,dict):
        raise ValueError("Temporal은 seconds/intensity 객체여야 합니다.")
    times=raw.get("seconds",[]); intensity=raw.get("intensity",[])
    if not isinstance(times,list) or not isinstance(intensity,list) or len(times)<3 or len(times)!=len(intensity):
        raise ValueError("Temporal은 동일 길이의 시간/강도 배열, 최소 3점이 필요합니다.")
    times=[number(t,"seconds",0) for t in times]
    if times[0]!=0 or any(a>=b for a,b in zip(times,times[1:])):
        raise ValueError("Temporal 시간은 0부터 시작하며 증가해야 합니다.")
    return dict(raw,seconds=times,intensity=[number(v,"intensity",0,10) for v in intensity])

def distribution(values, source_id, statistic_scope="observations"):
    values = sorted(number(x, "reference", 0, 10) for x in values)
    if not values:
        return {"status": "unknown", "mean": None, "sd": None, "median": None,
                "p10": None, "p90": None, "min": None, "max": None, "n": 0}
    def quantile(p):
        pos = (len(values)-1)*p
        i = int(pos)
        return values[i] + (values[min(i+1,len(values)-1)]-values[i])*(pos-i)
    return {"status": "measured", "mean": mean(values), "sd": stdev(values) if len(values)>1 else None,
            "median": median(values), "p10": quantile(.1) if len(values)>1 else None,
            "p90": quantile(.9) if len(values)>1 else None, "min": min(values), "max": max(values),
            "n": len(values), "source_id": source_id, "statistic_scope": statistic_scope}

def interval(stat, sensory=False):
    if not isinstance(stat, dict) or stat.get("status") != "measured":
        return None
    limit = 10 if sensory else None
    # Only reported / directly computed ranges: never manufacture mean +/- SD.
    pairs = (("p10","p90"), ("min","max"), ("mean","mean"))
    for lo, hi in pairs:
        if stat.get(lo) is not None and stat.get(hi) is not None:
            a,b = number(stat[lo],lo,0,limit),number(stat[hi],hi,0,limit)
            if a>b:
                raise ValueError("reference 하한은 상한보다 클 수 없습니다.")
            return a,b
    raise ValueError("measured reference에는 mean 또는 관측 범위가 필요합니다.")

def validate_reference(ref):
    ref=deepcopy(ref)
    if ref.get("data_status") not in STATES or not ref.get("id") or not ref.get("name"):
        raise ValueError("reference의 id/name/data_status를 확인하세요.")
    if ref["data_status"] != "unknown" and not ref.get("source_ids"):
        raise ValueError("reference 출처가 필요합니다.")
    for a, value in ref.get("sensory", {}).items():
        if a not in AXES:
            raise ValueError("reference의 알 수 없는 축: " + a)
        interval(value, True)
        for key in ("mean","sd","median","p10","p90","min","max"):
            if value.get(key) is not None:
                number(value[key],a+" "+key,0,10)
        if value.get("n") is not None:
            n=number(value["n"],"n",0)
            if n!=int(n):
                raise ValueError("reference n은 정수여야 합니다.")
    for layer in ("relative", "absolute"):
        canonical={}
        for compound, stat in ref.get(layer, {}).items():
            limits=interval(stat)
            unit_info(stat.get("unit"), layer)
            if layer=="relative" and limits is not None and limits[1]>100:
                raise ValueError("reference Area%는 100 이하이어야 합니다.")
            if layer == "relative" and not stat.get("method_id"):
                raise ValueError("reference Area%에는 method_id가 필요합니다.")
            name=ALIASES.get(compound.casefold(),compound)
            if name in canonical:
                raise ValueError("reference에 중복 성분 alias가 있습니다: "+name)
            canonical[name]=stat
        ref[layer]=canonical
    if ref.get("temporal") is not None:
        ref["temporal"]=temporal_values(ref["temporal"])
    return ref
