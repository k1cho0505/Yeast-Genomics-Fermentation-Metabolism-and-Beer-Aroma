"""Explicitly synthetic data for exercising the interface and model."""
import csv
import io
from dataclasses import dataclass

CONTEXT = "DEMO-ONLY"
SAMPLE = """compound,value,unit,status,lod
Ethyl hexanoate,6,ug/L,measured,
Linalool,14,ug/L,measured,
Citronellol,7,ug/L,measured,
Hexanal,ND,ug/L,ND,1
Benzaldehyde,unknown,ug/L,unknown,
"""
TARGET = """compound,value,unit
Ethyl hexanoate,10,ug/L
Linalool,8,ug/L
Citronellol,11,ug/L
Hexanal,2,ug/L
Benzaldehyde,2,ug/L
"""


def training_table():
    output = io.StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(("batch", "action", "level", "compound", "before", "after", "unit", "context"))
    inputs = [("Ethyl hexanoate", 6, 3.2), ("Linalool", 14, -4.4), ("Citronellol", 7, 3.2)]
    for level in (.5, .75, 1):
        for batch, offset in enumerate((-.3, -.1, .1, .3), start=1):
            for name, center, effect in inputs:
                start = center+offset
                end = start+level*effect+offset*.1
                writer.writerow((f"demo-{batch}", "가상 공정 A", level, name, f"{start:.3f}", f"{end:.3f}",
                                 "ug/L", CONTEXT))
    return output.getvalue()


@dataclass(frozen=True)
class Example:
    name: str
    sample: str
    target: str = ""
    training: str = ""
    context: str = ""
    layer: str = "absolute"
    method: str = ""


def profile(*rows):
    output = io.StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(("compound", "value", "unit"))
    writer.writerows(rows)
    return output.getvalue()


EXAMPLES = (
    Example("라거 · 균형 보정과 공정 학습", SAMPLE, TARGET, training_table(), CONTEXT),
    Example("IPA · 홉 성분 과다",
            profile(("Linalool", 24, "ug/L"), ("Myrcene", 18, "ug/L"),
                    ("Citronellol", 2, "ug/L"), ("Geraniol", 5, "ug/L")),
            profile(("Linalool", 14, "ug/L"), ("Myrcene", 10, "ug/L"),
                    ("Citronellol", 6, "ug/L"), ("Geraniol", 5, "ug/L"))),
    Example("밀맥주 · 에스터 부족과 단위 혼합",
            profile(("Isoamyl acetate", .45, "mg/L"), ("Ethyl hexanoate", 31, "ug/L"),
                    ("2-Phenylethanol", 6.5, "mg/L")),
            profile(("3-methylbutyl acetate", 900, "ug/L"), ("Ethyl hexanoate", .055, "mg/L"),
                    ("2-Phenylethanol", 6.5, "mg/L"))),
    Example("다크 에일 · 알데하이드 과다",
            profile(("Furfural", 70, "ug/L"), ("5-Methylfurfural", 22, "ug/L"),
                    ("Benzaldehyde", 14, "ug/L"), ("Ethyl octanoate", 5, "ug/L")),
            profile(("Furfural", 40, "ug/L"), ("5-Methylfurfural", 14, "ug/L"),
                    ("Benzaldehyde", 8, "ug/L"), ("Ethyl octanoate", 7, "ug/L"))),
    Example("미검출 · ND/unknown 처리",
            "compound,value,unit,status,lod\nHexanal,ND,ug/L,ND,1\nBenzaldehyde,unknown,ug/L,unknown,\nEthyl hexanoate,4,ug/L,measured,\n",
            profile(("Hexanal", 2, "ug/L"), ("Benzaldehyde", 5, "ug/L"),
                    ("Ethyl hexanoate", 8, "ug/L"))),
    Example("Area% · 문헌 목표 자동 비교",
            profile(("Ethyl hexanoate", 1.2, "Area%"), ("Ethyl octanoate", 2.1, "Area%"),
                    ("Linalool", .4, "Area%")),
            layer="relative", method="herkenhoff2024-hs-spme-tic"),
    Example("학습 범위 밖 · 공정 예측 보류",
            SAMPLE.replace("Linalool,14", "Linalool,17"), TARGET, training_table(), CONTEXT),
)
