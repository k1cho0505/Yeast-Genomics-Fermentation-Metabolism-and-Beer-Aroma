"""Editable concentration examples, with explicitly synthetic paired trials."""
from dataclasses import dataclass

from . import PRODUCT_TITLE
from .chem_demo import profile
from .craft_panel import COMPOUNDS


# Small hypothetical co-changes to exercise selection against a full-panel trial.
DEMO_CO_CHANGES = {
    "Acetaldehyde": -.012, "Ethyl acetate": -.01, "1-Propanol": -.01,
    "Isobutanol": -.01, "Isoamyl alcohol": -.01, "2-Phenylethanol": .012,
    "Isoamyl acetate": .012, "2-Phenylethyl acetate": .012, "Dimethyl sulfide": -.015,
    "Diacetyl": -.01, "2,3-Pentanedione": -.01,
}


@dataclass(frozen=True)
class Example:
    name: str
    values: dict
    changes: dict
    abv: float = .2
    sensitivity_probe: dict | None = None

    def evidence(self):
        before=profile(*( (compound,value,"mg/L") for compound,value in self.values.items() ))
        candidates=[]
        stages=(
            ("Combined treatment · Low change",self.changes,.65,False),
            ("Combined treatment · Moderate change",self.changes,1.,False),
            ("Combined treatment · High change",self.changes,1.3,False),
            ("Combined treatment · Sensory decline test",self.changes,1.6,True),
        )
        if len(self.changes)<len(self.values):
            full_panel=DEMO_CO_CHANGES | self.changes
            stages+=(("Joint trial changing all 11 compounds",full_panel,1.,False),)
        if self.sensitivity_probe:
            stages+=(("Sulfur reduction only",self.sensitivity_probe,1.,False),)
        for label,changes,factor,harsh in stages:
            pairs=[]
            for n,drift in enumerate((-.03,0,.03),start=1):
                processed={
                    key:round(value*(1+changes.get(key,0.)*factor*(1+drift)),9)
                    if isinstance(value,(float,int)) else value for key,value in self.values.items()
                }
                baseline={"balance":6.5,"body":5.5,"harshness":2.0,"off_flavour":2.0}
                exposed=dict(baseline)
                if harsh:
                    exposed.update(harshness=2.4,balance=6.2)
                pairs.append(dict(batch=f"demo-{n}",before=before,
                                  after=profile(*((k,v,"mg/L") for k,v in processed.items())),
                                  abv_before=self.abv,abv_after=self.abv,taste_before=baseline,taste_after=exposed))
            candidates.append(dict(name=label,trials=pairs,treatment=dict(
                method="Simulated joint treatment",conditions=f"Recorded simultaneous concentration changes for {label}",
                jointly_applied=True)))
        return dict(dataset_kind="synthetic_demo",sample=before,abv=self.abv,
                    review=dict(source=f"{PRODUCT_TITLE} simulated demonstration data",
                                paired_blind=True,same_recipe=True,operator_reviewed=True),candidates=candidates)


def make(name, amounts, changes, *, abv=.2, sensitivity_probe=None):
    data=dict(zip(COMPOUNDS,amounts,strict=True))
    probe={COMPOUNDS[i]:value for i,value in (sensitivity_probe or {}).items()}
    return Example(name,data,{COMPOUNDS[i]:value for i,value in changes.items()},abv=abv,sensitivity_probe=probe)


STANDARD_EXAMPLES=(
    make("Lager · Weak fruit and floral aromas",
         (.03847,15.861,17.026,17.464,.018101,.23737,.14098,.12831,.022145,.0060245,.000097438),{6:.12,7:.10,5:.10}),
    make("Pale ale · Low fruit esters",
         (.0065081,4.3474,27.426,7.8574,.0050707,.2439,.1975,.014634,.07846,.0087777,.00061768),{6:.13,5:.08}),
    make("IPA · High sulfur, threshold-sensitive",
         (.21941,6.7889,13.548,21.007,.093564,.2137,.063412,.07068,.23934,.0029363,.00029838),
         {5:.12,7:.10},sensitivity_probe={8:-.12}),
    make("Stout · Weak fruit and floral aromas",
         (.15726,24.207,24.848,29.937,.13713,.24717,.71877,.39865,.01319,.013939,.00030741),{6:.13,7:.12}),
    make("Porter · Excess buttery compounds",
         (.011427,3.7905,11.983,46.356,.065464,.54299,.60858,.052648,.033666,.051537,.00080984),{9:-.12,10:-.08}),
    make("Wheat beer · Banana and floral imbalance",
         (.013974,13.144,25.821,44.76,.031425,1.6311,2.0403,1.0737,.022038,.0055684,.0006119),{6:.13,7:.12,5:-.04}),
    make("Herb ale · Low floral esters",
         (.18375,31.662,47.137,78.923,.048139,.20806,.85122,.58765,.0075984,.035137,.00027217),{7:.14,5:.12}),
    make("Kölsch · Weak fruit aroma",
         (.0032708,4.2236,5.2392,8.7364,.028627,.41014,.2189,.13367,.19691,.0092512,.00018929),
         {6:.12,5:.05}),
    make("11 compounds together · Amber ale",
         (1.4925,26.445,31.686,28.279,.07108,.075003,.7423,.14567,.35396,.0476,.00027423),
         {0:-.08,1:-.05,2:-.04,3:-.05,4:-.06,5:.11,6:.12,7:.10,8:-.09,9:-.11,10:-.07}),
)


EXAMPLES=(
    make("Low · Very weak aroma",
         (.0083391,1.6899,2.9844,2.8273,.015944,.080467,.042503,.022958,.006655,.0014902,.000065131),
         {6:.135,5:.135,7:.135},abv=.05),
    make("Low · Almost no floral aroma",
         (.0081191,1.2627,3.0137,1.6606,.0074917,.039526,.11535,.017826,.0093866,.003563,.000030641),
         {5:.135,7:.135},abv=.12),
    make("Low · Strong sulfur aroma",
         (.0023216,2.2168,2.2163,4.1727,.0078798,.059717,.097842,.034016,.36426,.0010194,.000083416),
         {8:-.135,6:.135,5:.135,7:.135},abv=.28),
    make("Low · Weak fermentation aroma",
         (.014045,1.2824,3.5078,7.3797,.01066,.14843,.029456,.044784,.017392,.0040658,.000097326),
         {6:.135,7:.135,5:.135},abv=.38),
    make("Low · Esters with faint floral notes",
         (.0071874,3.9495,9.2001,11.625,.020464,.041213,.36158,.095879,.0079105,.0049644,.000038561),
         {7:.135,5:.135,6:.0093},abv=.44),
    make("Medium · Weak floral and malt aromas",
         (.030015,1.9477,6.6656,16.175,.024911,.19778,.21376,.12347,.021337,.0012524,.000036314),
         {5:.135,7:-.135},abv=.08),
    make("Medium · Fruit and floral imbalance",
         (.0045409,1.5781,12.606,33.238,.042223,.11743,.071741,.032023,.024941,.005502,.000044531),
         {6:.135,5:.135,7:.135},abv=.20),
    make("Medium · Excess buttery aroma",
         (.02312,1.2495,8.6475,27.895,.02889,.39946,.067507,.11081,.011693,.079186,.00073937),
         {9:-.135,10:-.135,7:.135,6:.135,5:.135},abv=.32),
    make("Medium · Floral aroma dominates",
         (.010599,9.2364,10.659,20.738,.024643,1.1081,.34638,1.8671,.010047,.0085938,.0001208),
         {7:-.135,6:-.135,5:-.0573},abv=.40),
    *STANDARD_EXAMPLES,
    make("High · Close to lager",
         (.032041,11.423,18.283,19.521,.064178,.37112,.15217,.11508,.051019,.0061565,.00022296),
         {6:.10,5:.10,7:.10},abv=.10),
    make("High · Close to IPA",
         (.25399,19.418,23.731,19.102,.043689,.25867,.48355,.14307,.077122,.0082398,.00010085),
         {8:-.0435,5:.10,7:-.0925,6:-.10,0:-.10,1:-.10,2:-.0138},abv=.25),
    make("High · Close to porter",
         (.033535,20.251,23.363,35.735,.067576,.64237,1.4477,.58248,.030926,.028525,.00025212),
         {7:.10,6:.10,5:.10},abv=.35),
    make("High · Close to wheat beer",
         (.038664,21.666,16.831,56.236,.12041,.91301,2.3854,1.25,.043413,.0083346,.00034673),
         {6:.10,7:.10,5:.10},abv=.45),
    make("High · Similar ale aroma balance",
         (.071443,6.6813,22.064,15.531,.076244,.57392,.40371,.14981,.040572,.022063,.00019098),
         {5:.10,7:.10,6:.10},abv=.15),
    make("Target +10 pp · Herb ale",
         (.39776,33.068,34.27,71.321,.0674,1.075,2.0171,1.9763,.060255,.056521,.00072139),
         {0:-.435,8:-.24,9:-.34,10:-.28,5:.1241,6:-.0315,7:.0235}),
    make("Target +10 pp · Pale ale",
         (.074738,10.277,20.234,11.11,.038024,.46058,.2722,.0093647,.1793,.012407,.00095205),
         {0:-.3759,8:-.2065,9:-.2008,10:-.28,5:.0291,6:.13,7:.0495}),
    make("Target +10 pp · Amber ale",
         (.41061,15.39,21.558,54.612,.12666,1.3549,.64362,.44691,.18079,.011394,.00034579),
         {0:-.3941,8:-.24,9:-.1964,10:-.2475,5:.093,6:.098,7:.0704}),
    make("High · Near-identical aroma",
         (.012251,5.4162,30.461,67.733,.11611,.85602,.12313,.065302,.06312,.015804,.00020136),
         {6:-.0102,5:.0436,7:.0288,8:-.0377,0:-.0379,4:-.0539,2:-.008},abv=.30),
)
