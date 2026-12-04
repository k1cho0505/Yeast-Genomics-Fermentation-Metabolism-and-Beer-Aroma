"""Group published Donadini product estimates using the original scale."""
from .schema import distribution


SOURCE = "donadini2026"
SCOPE = "between reported product means; not panelist-level distribution"

NATIVE_LABELS = {
    "CO2": "탄산감", "Astringent": "떫은맛", "Bitter after taste": "쓴맛 여운",
    "Honey": "꿀 향미", "Sour": "신맛", "Solvent-like": "용제 유사 향미", "Phenolic": "페놀성 향미",
}

GROUPS = (
    ("pilsen", ("RBa", "RBf", "RBh")),
    ("generic_lager", ("RBb", "RBc", "RBe", "RBg")),
    ("weizen", ("RBd",)),
)


def add_bundled_sensory(database):
    study = database["sources"][SOURCE]
    raw = study["raw_regular_rows"]
    columns = study["raw_columns"]
    refs = {item["id"]: item for item in database["targets"]}
    for target_id, product_codes in GROUPS:
        by_column = {column: [raw[code][i] for code in product_codes] for i, column in enumerate(columns)}
        target = refs[target_id]
        target["sensory_products"] = list(product_codes)
        target["sensory_native"] = {
            column: dict(distribution(by_column[column], SOURCE, SCOPE), label=label,
                         scale=[1, 9], table=3, page=6, score_used=False)
            for column, label in NATIVE_LABELS.items()
        }
