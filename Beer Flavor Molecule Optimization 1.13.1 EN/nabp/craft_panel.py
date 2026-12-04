"""The complete, same-method volatile panel of 26 measured craft beers."""
import json
from pathlib import Path

from .aroma import aroma_result, catalog, key_for


with (Path(__file__).parent / "data" / "craft_beers.json").open(encoding="utf-8") as source:
    STUDY = json.load(source)

COMPOUNDS = tuple(name for name, _unit in STUDY["compounds"])


def reference_beers():
    registered = catalog()[1]
    beers = []
    for sample, style, abv, amounts in STUDY["samples"]:
        rows = {}
        for (name, unit), concentration in zip(STUDY["compounds"], amounts, strict=True):
            key = key_for(name)
            if key not in registered or concentration is None:
                raise ValueError(f"Check the {name} setting for reference beer {sample}.")
            rows[key] = dict(name=name, value=concentration * (1000 if unit == "mg/L" else 1),
                             status="measured")
        group = STUDY["style_groups"].get(style, style)
        beers.append(dict(id=f"craft-{sample:02d}", name=f"{style} · {sample:02d}", style=group, sample_id=sample,
                          abv=abv, rows=rows, matrix="beer", method=STUDY["method"], source=STUDY["source"]))
    return beers


def compare(sample_text, *, abv=None, demo=False):
    references = reference_beers()
    result = aroma_result(sample_text, abv=abv, demo=demo, references=references, minimum_compounds=len(COMPOUNDS))
    shared = set(result["common_panel"])
    result.update(schema_version=2,
                  reference_study=STUDY["citation"],
                  required_compounds=list(COMPOUNDS),
                  missing_compounds=[name for name in COMPOUNDS if key_for(name) not in shared])
    by_id = {beer["id"]: beer for beer in references}
    for target in result["ranked_targets"]:
        reference = by_id[target["id"]]
        target.update(rows=reference["rows"], style=reference["style"], sample_id=reference["sample_id"])
    return result
