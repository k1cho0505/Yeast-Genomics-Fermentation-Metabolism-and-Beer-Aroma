"""Chemical comparison for samples without tasting data."""
import argparse
import csv
import io
import json
import re
from pathlib import Path
from statistics import mean

from .calibration import learn_action_levels
from .engine import database, gap
from .schema import ALIASES, TERPENES, chemistry_values, interval, number, unit_info


def compound_key(name):
    clean = " ".join(name.strip().split())
    return ALIASES.get(clean.casefold(), clean).casefold()


def table_rows(text, aliases, required):
    text = text.lstrip("\ufeff").strip("\r\n ")
    if not text:
        raise ValueError("The concentration table is empty.")
    first = text.splitlines()[0]
    delimiter = max(("\t", ";", ","), key=first.count)
    try:
        reader = csv.DictReader(io.StringIO(text), delimiter=delimiter, strict=True)
        headers = [aliases.get(h.strip().casefold(), h.strip().casefold()) for h in reader.fieldnames or []]
        if len(set(headers)) != len(headers):
            raise ValueError("Column names must be unique.")
        if missing := required - set(headers):
            raise ValueError("Missing columns: " + ", ".join(sorted(missing)))
        reader.fieldnames = headers
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f"Row {reader.line_num} has the wrong number of columns.")
            row = {key: value.strip() for key, value in row.items()}
            if any(row.values()):
                yield reader.line_num, row
    except csv.Error as exc:
        raise ValueError(f"Check the table format: {exc}") from exc


def unit_and_layer(raw):
    unit = raw.strip().replace("µ", "u").replace("μ", "u").casefold()
    units = {"mg/l": ("mg/L", "absolute"), "ug/l": ("ug/L", "absolute"),
             "area%": ("Area%", "relative"), "area %": ("Area%", "relative")}
    if unit not in units:
        raise ValueError(f"Unsupported unit {raw!r}. Use mg/L, µg/L or Area%.")
    return units[unit]


def numeric_cell(value):
    return value.replace(",", ".") if re.fullmatch(r"[+-]?\d+,\d+", value) else value


CHEM_HEADERS = {"성분": "compound", "성분명": "compound", "농도": "value", "측정값": "value",
                "단위": "unit", "상태": "status", "검출한계": "lod", "분석법": "method_id"}


def read_profile(text, default_method=""):
    source = {}
    for line, row in table_rows(text, CHEM_HEADERS, {"compound", "value", "unit"}):
        try:
            unit, layer = unit_and_layer(row["unit"])
            name, cell = row["compound"], row["value"]
            if not name:
                raise ValueError("성분명이 비어 있습니다.")
            inferred = {"nd": "ND", "미검출": "ND", "unknown": "unknown", "미측정": "unknown", "": "unknown"}
            marked = inferred.get(cell.casefold())
            status_input = row.get("status", "").casefold()
            status = inferred.get(status_input, status_input) if status_input else marked or "measured"
            if cell and marked and status != marked:
                raise ValueError("측정값과 상태가 서로 다릅니다.")
            item = dict(compound=name, unit=unit, layer=layer, status=status,
                        value=None if marked else numeric_cell(cell))
            if lod := row.get("lod", ""):
                item["lod"] = number(numeric_cell(lod), "lod", 0)
                if item["lod"] == 0:
                    raise ValueError("검출한계는 0보다 커야 합니다.")
            if layer == "relative":
                item["method_id"] = row.get("method_id") or default_method
            item = chemistry_values([item])[0]
            _, factor = unit_info(unit, layer)
            key = (layer, compound_key(name))
            if key in source:
                raise ValueError(f"같은 단위 그룹에서 중복된 성분입니다: {name}")
            item["original_unit"] = unit
            item["unit"] = "ug/L" if layer == "absolute" else "Area%"
            for field in ("value", "lod"):
                if item.get(field) is not None:
                    item[field] = number(item[field] * factor, field, 0, 100 if layer == "relative" else None)
            source[key] = item
        except ValueError as exc:
            raise ValueError(f"{line}행: {exc}") from exc
    if not source:
        raise ValueError("데이터 행이 없습니다.")
    return source


def read_calibration(text):
    if not text.strip():
        return []
    records = []
    for line, row in table_rows(text, {}, {"batch", "action", "level", "compound", "before", "after", "unit", "context"}):
        try:
            if not all(row[k] for k in ("batch", "action", "compound", "context")):
                raise ValueError("batch, action, compound, context가 필요합니다.")
            unit, layer = unit_and_layer(row["unit"])
            if layer != "absolute":
                raise ValueError("실험 효과 학습에는 절대정량 자료를 사용하세요.")
            _, factor = unit_info(unit, layer)
            values = {k: number(number(numeric_cell(row[k]), k, 0)*factor, k, 0)
                      for k in ("before", "after")}
            records.append(dict(row, compound=compound_key(row["compound"]),
                                level=number(numeric_cell(row["level"]), "level", 0, 1), **values))
        except ValueError as exc:
            raise ValueError(f"실험표 {line}행: {exc}") from exc
    if not records:
        raise ValueError("실험표에 데이터 행이 없습니다.")
    return records


def user_target(profile, layer):
    limits = {key: dict(bounds=(row["value"], row["value"]), method_id=row.get("method_id"))
              for (kind, key), row in profile.items() if kind == layer and row["status"] == "measured"}
    if not limits:
        raise ValueError("선택한 단위 그룹의 목표표에 측정값이 필요합니다.")
    return {"id": "user", "name": "사용자 목표표", "source": "사용자 입력", "limits": limits}


def built_in_targets(layer, db):
    targets = []
    for target in db["targets"]:
        limits = {}
        for name, descriptor in target.get(layer, {}).items():
            bounds = interval(descriptor)
            if bounds is not None:
                _, factor = unit_info(descriptor["unit"], layer)
                limits[compound_key(name)] = dict(bounds=tuple(v*factor for v in bounds),
                                                 method_id=descriptor.get("method_id"))
        if limits:
            targets.append(dict(id=target["id"], name=target["name"], source=target["source_ids"], limits=limits))
    return targets


def compatible(sample, target):
    return {key for key, row in sample.items() if key in target["limits"]
            and row["method_id"] == target["limits"][key]["method_id"]}


def point_score(value, bounds):
    lo, hi = bounds
    closest = min(max(lo, value), hi)
    return 100.0 if value == closest else 100*(min(value, closest)/max(value, closest))


def score(values, target, keys):
    return mean(point_score(values[k], target["limits"][k]["bounds"]) for k in sorted(keys)) if keys else None


def choose_target(sample, targets):
    eligible = []
    for target in targets:
        shared = compatible(sample, target)
        if len(shared) >= 3 and 2*len(shared) >= max(len(sample), len(target["limits"])):
            eligible.append((target, shared))
    keys = set.intersection(*(shared for _, shared in eligible)) if eligible else set()
    if len(keys) < 3:
        return None, [], set()
    values = {k: row["value"] for k, row in sample.items()}
    ranked = sorted(((score(values, t, keys), t) for t, _ in eligible),
                    key=lambda item: (-item[0], item[1]["id"]))
    rankings = [dict(id=t["id"], name=t["name"], similarity=s, common_count=len(keys)) for s, t in ranked]
    # Tied profiles do not support an automatic choice of a unique style.
    selected = None if len(ranked) > 1 and abs(ranked[0][0]-ranked[1][0]) < 1e-9 else ranked[0][1]
    return selected, rankings, keys


def diagnostics(sample, target, fraction, can_project=True):
    rows = []
    for key, row in sample.items():
        bound = target["limits"].get(key)
        result = dict(compound=row["compound"], status=row["status"], value=row["value"],
                      unit=row["unit"], direction="unknown", target=None, gap=None, scenario=None)
        rows.append((key, result))
        if not bound or row.get("method_id") != bound["method_id"]:
            result["reason"] = "목표값 또는 동일 분석법 자료 없음"
            continue
        lo, hi = bound["bounds"]
        result["target"] = [lo, hi]
        if row["status"] == "ND":
            lod = row.get("lod")
            if lod is not None and 0 < lod <= lo:
                result["direction"] = "shortage"
            elif lod is not None and lo == 0 and lod <= hi:
                result["direction"] = "within_range"
            result["reason"] = "ND의 검출한계로 판단, 정량 차이 보류"
            continue
        if row["status"] != "measured":
            result["reason"] = "샘플 미측정"
            continue
        delta, direction = gap(row["value"], (lo, hi))
        # Convex combination avoids cancellation at the exact target and bounds.
        nearest = min(max(lo, row["value"]), hi)
        scenario = (1-fraction)*row["value"] + fraction*nearest if can_project else None
        result.update(direction=direction, gap=delta, scenario=scenario)
    return rows


def analyze_profile(sample_text, target_text="", *, layer="absolute", fraction=.75, method_id="",
                    calibration_text="", context="", demo=False, db=None, selected_id=None):
    if layer not in {"absolute", "relative"}:
        raise ValueError("absolute 또는 relative 단위 그룹을 선택하세요.")
    fraction = number(fraction, "모의 보정 비율", 0, 1)
    sample_all = read_profile(sample_text, method_id)
    sample = {key: dict(row, method_id=row.get("method_id"))
              for (kind, key), row in sample_all.items() if kind == layer}
    measured = {k: row for k, row in sample.items() if row["status"] == "measured"}
    if not measured:
        raise ValueError("선택한 단위 그룹에 측정값이 필요합니다.")
    ranking, common = [], set()
    if target_text.strip():
        target = user_target(read_profile(target_text, method_id), layer)
    else:
        targets = built_in_targets(layer, db if db is not None else database())
        target, ranking, common = choose_target(
            measured, targets)
        if selected_id is not None and any(row["id"] == selected_id for row in ranking):
            target = next(row for row in targets if row["id"] == selected_id)
    out = dict(mode="synthetic_demo" if demo else "user_data", layer=layer,
               target=None, ranked_targets=ranking, ranking_panel=sorted(common),
               sample_measurements=list(sample.values()),
               excluded_other_layer=len(sample_all)-len(sample), rows=[], current_similarity=None,
               scenario_similarity=None, scenario_fraction=fraction, learned=None,
               prediction_status="needs_calibration")
    if target is None:
        out["message"] = ("동률인 목표가 있습니다. 비교 목록에서 목표를 선택하세요." if ranking else
                          "호환 문헌 목표가 부족합니다. 같은 단위의 목표 성분표를 넣어 주세요.")
        out["rows"] = [dict(compound=row["compound"], value=row["value"], unit=row["unit"], status=row["status"],
                            direction="unknown", target=None, gap=None, scenario=None) for row in sample.values()]
        return out
    out["target"] = {k: target[k] for k in ("id", "name", "source")}
    rows = diagnostics(sample, target, fraction, layer == "absolute")
    out["rows"] = [row for _, row in rows]
    by_key = dict(rows)
    keys = common if ranking else compatible(measured, target)
    if not keys:
        out["message"] = "샘플과 목표에서 정량 비교 가능한 공통 성분이 없습니다."
        return out
    present = {k: row["value"] for k, row in measured.items()}
    out["coverage"] = dict(compared=len(keys), matched=sorted(keys), sample_measured=len(measured),
                           target_measured=len(target["limits"]), target_only=sorted(set(target["limits"])-set(sample)))
    out["current_similarity"] = score(present, target, keys)
    out["dry_hopping_overage"] = [row["compound"] for key, row in rows
                                 if key in {c.casefold() for c in TERPENES} and row["direction"] == "excess"]
    if layer != "absolute":
        out["message"] = "Area%는 면적 비율입니다. 성분 간 영향이 있어 정량 차이 진단만 제공합니다."
        return out
    out["scenario_similarity"] = score({k: by_key[k]["scenario"] for k in keys}, target, keys)
    records = read_calibration(calibration_text)
    if not records:
        out["message"] = "목표 차이와 모의 결과를 계산했습니다. 공정 효과 학습에는 전후 실험표가 필요합니다."
        return out
    if not context.strip():
        raise ValueError("학습을 적용하려면 실험표와 동일한 공정 조건 ID(context)를 입력하세요.")
    models, rejected = learn_action_levels(records, present, context.strip())
    candidates = []
    for model in models:
        after = model["after"]
        if keys - set(after):
            rejected.append(f"{model['action']} / {model['level']:g}: 비교 성분 전부의 검증 자료가 필요합니다.")
            continue
        if any(key not in keys and pred != present[key] for key, pred in after.items()):
            rejected.append(f"{model['action']} / {model['level']:g}: 목표 미확인 성분의 예측 변화가 있습니다.")
            continue
        violates = False
        conservative = {}
        for key in keys:
            start = present[key]
            lo, hi = target["limits"][key]["bounds"]
            allowed_lo, allowed_hi = min(lo, start), max(hi, start)
            low, high = model["envelope"][key]
            if low < allowed_lo-1e-9 or high > allowed_hi+1e-9:
                violates = True
                break
            conservative[key] = min(point_score(low, (lo, hi)), point_score(high, (lo, hi)))
        if violates:
            rejected.append(f"{model['action']} / {model['level']:g}: 방향 위반 또는 목표 범위 초과 가능성.")
            continue
        expected = score(after, target, keys)
        worst = mean(conservative[k] for k in sorted(keys))
        if worst <= out["current_similarity"]+1e-9:
            rejected.append(f"{model['action']} / {model['level']:g}: 관측 검증 오차를 반영하면 개선 근거가 부족합니다.")
            continue
        candidates.append(dict(model, similarity=expected, conservative_similarity=worst))
    out["learning_notes"] = rejected
    out["learned"] = max(candidates, key=lambda model: (model["conservative_similarity"],
                                                       model["similarity"], -model["level"]), default=None)
    if out["learned"] is not None:
        out["prediction_status"] = "synthetic_demo_prediction" if demo else "experimental_prediction"
        out["message"] = "기록된 공정 수준 중 보정 후보를 골랐습니다. 별도 실험으로 확인해 주세요."
    else:
        out["message"] = "검증과 방향 조건을 만족한 공정 후보가 없습니다."
    return out


def main():
    parser = argparse.ArgumentParser(description="NABP chemical workbench")
    parser.add_argument("--sample", type=Path, required=True)
    parser.add_argument("--target", type=Path)
    parser.add_argument("--training", type=Path)
    parser.add_argument("--context", default="")
    parser.add_argument("--layer", choices=["absolute", "relative"], default="absolute")
    parser.add_argument("--method-id", default="")
    parser.add_argument("--fraction", type=float, default=.75)
    parser.add_argument("--demo", action="store_true")
    args = parser.parse_args()
    def content(path):
        return path.read_text(encoding="utf-8-sig") if path else ""
    try:
        print(json.dumps(analyze_profile(content(args.sample), content(args.target), layer=args.layer,
                                        method_id=args.method_id, fraction=args.fraction, context=args.context,
                                        calibration_text=content(args.training), demo=args.demo),
                         ensure_ascii=True, allow_nan=False, indent=2))
    except (ValueError, OSError) as exc:
        parser.exit(2, f"{exc}\n")


if __name__ == "__main__":
    main()
