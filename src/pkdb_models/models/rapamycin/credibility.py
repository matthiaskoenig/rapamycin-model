"""The contexts of use of the rapamycin model and the evidence of its credibility.

Every context of use (COU) answers one question with the adopted fit `PK`
(`MODEL.adopted_fits()`) and draws its evidence from the validation data of
`fitting/mapping_collections.py`, which is split by the question it answers:
the interactions (`INTERACTION_VALIDATION`), the doses (`DOSE_VALIDATION`,
empty for rapamycin), the held-out subjects (`Unclaimed`, the validation data
which no other evidence claims) and the limitations (`LIMITATION_VALIDATION`,
data of a population, a formulation or a process the model does not describe,
subtracted from every COU). See `docs/credibility.md` of pkpdsim for the
vocabulary.

Rapamycin is measured in whole blood, which is what the model is fitted to and
what the COUs claim (`Carm_blood_rap`, the blood to plasma ratio 142 as
`Kbc_rap`). No study of the model gives rapamycin intravenously, so the
clearance and the bioavailability are not separated: the fraction absorbed and
the metabolism of the gut wall are fixed to the oral bioavailability of the
Rapamune label and the fit adjusts the hepatic clearance (P1 of `TODO.md`).
Every COU therefore rests on that split, which is stated in its domain instead
of being hidden.

The interactions carry the validation of this model: the arms with a
coadministered inhibitor or inducer of CYP3A4, CYP3A5 and P-glycoprotein are
held out of the fit and simulated with activity factors which are not fitted.
The doses have no validation data at all and the fed state has none either,
which is declared and not repaired: both COUs reach no verdict
(`insufficient_evidence`), no minimum is lowered and no claim narrowed.

The questions, levels and domains follow the data. The influence, the
consequence and the rationale of every COU are a draft for the review of the
modeller.
"""

from pkpdsim.fit import metadata_filter
from pkpdsim.metadata import Coadministration, Dosing, Fasting, Health, Route
from sbmlsim.credibility import (
    ContextOfUse,
    CouLevel,
    Credibility,
    Domain,
    Evidence,
    EvidenceRole,
    Level,
    QuantityOfInterest,
    Unclaimed,
)
from sbmlsim.fit.filters import named_filter
from sbmlsim.fit.variability import Variability
from sbmlsim.simulation.sampling import LogNormal

from pkdb_models.models.rapamycin.fitting.mapping_collections import (
    INTERACTION_VALIDATION,
    LIMITATION_VALIDATION,
)

#: the whole blood concentration of rapamycin, the observable of the fit and of
#: therapeutic drug monitoring
_BLOOD = QuantityOfInterest(
    "Carm_blood_rap", "the whole blood concentration of rapamycin"
)
#: the plasma concentration, measured by Leung2006 alone
_PLASMA = QuantityOfInterest("Carm_rap", "the plasma concentration of rapamycin")

#: single oral doses in healthy adults without an interacting coadministration,
#: the domain of the doses and of the fed state
_HEALTHY_PO = {
    "route": (Route.PO,),
    "health": (Health.HEALTHY,),
    "coadministration": (Coadministration.NONE,),
    "dosing": (Dosing.SINGLE,),
}

#: the fit mappings of the domain `_HEALTHY_PO`
_HEALTHY_PO_FILTER = metadata_filter(
    route={Route.PO},
    health={Health.HEALTHY},
    coadministration={Coadministration.NONE},
    dosing={Dosing.SINGLE},
)

#: the fasted arms of healthy adults, against which the fed state is read
_FASTED_FILTER = metadata_filter(
    route={Route.PO},
    health={Health.HEALTHY},
    coadministration={Coadministration.NONE},
    fasting={Fasting.FASTED},
)

#: the fed arms of healthy adults (Zimmerman1999, a high fat meal)
_FED_FILTER = metadata_filter(
    route={Route.PO},
    health={Health.HEALTHY},
    coadministration={Coadministration.NONE},
    fasting={Fasting.FED},
)

#: the coadministered drugs of the interaction arms of `INTERACTION_VALIDATION`
_INTERACTING = (
    Coadministration.CYCLOSPORINE,
    Coadministration.DILTIAZEM,
    Coadministration.RIFAMPICIN,
    Coadministration.RITONAVIR,
    Coadministration.TACROLIMUS,
)

#: the variability between the subjects and between the studies, the input of
#: the visual predictive check (`run_credibility --variability`). The
#: coefficients of variation are a draft for the review of the modeller,
#: typical values of the between-subject variability of population PK analyses
#: of rapamycin, not estimated: the hepatic clearance, the dissolution of the
#: tablet, the permeability of the gut wall and the body weight of a subject,
#: and the clearance and the dissolution of a study (its population, its
#: formulation and its assay)
VARIABILITY = Variability(
    {
        "LI__RAP2RX_k": LogNormal(cv=0.35),
        "Ka_dis_rap": LogNormal(cv=0.4),
        "GU__PS_mu_ref_rap": LogNormal(cv=0.3),
        "BW": LogNormal(cv=0.15),
    },
    between=Variability(
        {"LI__RAP2RX_k": LogNormal(cv=0.3), "Ka_dis_rap": LogNormal(cv=0.3)}
    ),
)

CREDIBILITY = Credibility(
    contexts=(
        ContextOfUse(
            id="describe",
            title="Describe the data of the fit",
            question=(
                "Does the model describe the whole blood pharmacokinetics of "
                "rapamycin it was fitted to?"
            ),
            level=CouLevel.C1,
            influence=Level.LOW,
            consequence=Level.LOW,
            quantities=(_BLOOD, _PLASMA),
            domain=Domain(
                metadata={
                    "route": (Route.PO,),
                    "health": (
                        Health.HEALTHY,
                        Health.RENAL_TRANSPLANT,
                        Health.HEPATIC_IMPAIRMENT,
                        Health.RENAL_IMPAIRMENT,
                    ),
                    "dosing": (Dosing.SINGLE, Dosing.MULTIPLE),
                },
                statement=(
                    "the training data of the fit PK: single oral doses of 0.5 "
                    "to 40 mg of the Rapamune tablet and solution in healthy "
                    "adults, the repeated doses of the stable transplant "
                    "patients, fasted and with a high fat meal; the plasma "
                    "concentration is claimed for the one study which measures "
                    "it (Leung2006) and the total radioactivity is not claimed "
                    "at all, its blood to plasma ratio being an assumption of "
                    "the model"
                ),
            ),
            evidence=(
                Evidence(
                    "pharmacokinetics",
                    EvidenceRole.CALIBRATION,
                    metadata_filter(route={Route.PO}),
                    "the fitted whole blood and plasma concentrations of rapamycin",
                    fit="PK",
                ),
            ),
            rationale=(
                "The figures of the rapamycin studies draw the fitted simulation "
                "over the whole blood concentrations it was fitted to, so a "
                "reader judges the description against its data (influence low); "
                "the description fixes no dose, the doses, the fed state and the "
                "interactions have COUs of their own (consequence low)."
            ),
        ),
        ContextOfUse(
            id="dose",
            title="Single oral doses in healthy adults",
            question=(
                "Which whole blood concentration of rapamycin follows from a "
                "single oral dose within the range of the data in healthy adults?"
            ),
            level=CouLevel.C2,
            influence=Level.MEDIUM,
            consequence=Level.MEDIUM,
            quantities=(_BLOOD,),
            domain=Domain(
                metadata=_HEALTHY_PO,
                statement=(
                    "single oral doses of 0.5 to 40 mg of the Rapamune tablet "
                    "and solution in healthy adults, fasted or with a meal; the "
                    "exposure per dose rests on the fixed split between the "
                    "fraction absorbed and the metabolism of the gut wall, which "
                    "no intravenous datum separates"
                ),
            ),
            evidence=(
                Evidence(
                    "subjects",
                    EvidenceRole.VALIDATION,
                    Unclaimed(within=_HEALTHY_PO_FILTER),
                    "the validation data of single oral doses in healthy adults "
                    "which no other COU claims",
                    fit="PK",
                ),
                Evidence(
                    "fitted",
                    EvidenceRole.CALIBRATION,
                    _HEALTHY_PO_FILTER,
                    "the fitted single oral doses in healthy adults, shown with "
                    "the validation, which decides",
                    fit="PK",
                ),
            ),
            rationale=(
                "C2: a dose inside the range of the training data, whose profile "
                "comes from the interpolation of the model (influence medium); "
                "rapamycin has a narrow therapeutic range and is dosed on its "
                "whole blood trough, so a wrong exposure per dose misses the "
                "window (consequence medium). `DOSE_VALIDATION` of rapamycin is "
                "empty and every validation datum of a single oral dose in "
                "healthy adults is a limitation (the nano-amorphous powder of "
                "BasaDenes2019, the gastric bypass patients of Rogers2008, the "
                "total radioactivity of Leung2006), so this COU has no "
                "independent datum and reaches no verdict. The minimum is not "
                "lowered and the claim is not narrowed: the COU needs a dose or "
                "a cohort of the Rapamune formulation which the fit does not use."
            ),
        ),
        ContextOfUse(
            id="interaction",
            title="Interacting coadministration",
            question=(
                "Does the model predict the whole blood pharmacokinetics of "
                "rapamycin with a coadministered inhibitor or inducer of CYP3A4, "
                "CYP3A5 and P-glycoprotein?"
            ),
            level=CouLevel.C3,
            influence=Level.HIGH,
            consequence=Level.HIGH,
            quantities=(_BLOOD,),
            domain=Domain(
                metadata={
                    "route": (Route.PO,),
                    "coadministration": _INTERACTING,
                },
                statement=(
                    "the coadministered drugs of the held-out arms: cyclosporine "
                    "(Kelly1999, Zimmerman1997, Zimmerman2003, together and four "
                    "hours apart), diltiazem (Bottiger2001), rifampicin "
                    "(Tortorici2014, induction), ritonavir (Zha2022, inhibition) "
                    "and tacrolimus (Tortorici2013, no interaction in the data, "
                    "AUC ratios 0.97 and 1.07). The activity factors of the "
                    "interacting proteins are not fitted, so these arms are "
                    "predictions; the cyclosporine arms are stable renal "
                    "transplant patients on their comedication"
                ),
            ),
            evidence=(
                Evidence(
                    "interactions",
                    EvidenceRole.VALIDATION,
                    named_filter(INTERACTION_VALIDATION),
                    "the held-out arms with an interacting coadministration, "
                    "simulated with activity factors which no fit adjusts",
                    fit="PK",
                ),
            ),
            rationale=(
                "C3: the interaction is an extrapolation of the model, the "
                "activity factors of CYP3A4, CYP3A5 and P-glycoprotein times the "
                "mechanism of the gut wall and the liver, and a drug which no "
                "study gave rests entirely on it (influence high); rapamycin is "
                "dosed to a trough in transplant patients who take "
                "cyclosporine, diltiazem or an azole, so a missed interaction is "
                "a rejection or a toxicity (consequence high). The 16 held-out "
                "mappings of this COU are the independent evidence of the model, "
                "and they test both directions, inhibition and induction."
            ),
        ),
        ContextOfUse(
            id="food",
            title="The fed state",
            question=(
                "Which whole blood concentration of rapamycin follows from a "
                "single oral dose taken with a high fat meal?"
            ),
            level=CouLevel.C3,
            influence=Level.MEDIUM,
            consequence=Level.MEDIUM,
            quantities=(_BLOOD,),
            domain=Domain(
                metadata={
                    "route": (Route.PO,),
                    "health": (Health.HEALTHY,),
                    "coadministration": (Coadministration.NONE,),
                    "fasting": (Fasting.FED, Fasting.FASTED),
                },
                statement=(
                    "a single oral dose of the Rapamune tablet with a high fat "
                    "meal against the same dose fasted (Zimmerman1999), which "
                    "the model describes with the two fed factors "
                    "`f_fabs_fed_rap` on the fraction absorbed and "
                    "`f_dis_fed_rap` on the dissolution; both are fitted, so the "
                    "fed state is calibrated and not validated"
                ),
            ),
            evidence=(
                Evidence(
                    "fed",
                    EvidenceRole.CALIBRATION,
                    _FED_FILTER,
                    "the fitted fed arm of Zimmerman1999",
                    fit="PK",
                ),
                Evidence(
                    "fasted",
                    EvidenceRole.CALIBRATION,
                    _FASTED_FILTER,
                    "the fitted fasted arms of healthy adults, the reference of "
                    "the fed factors",
                    fit="PK",
                ),
            ),
            rationale=(
                "C3: the two fed factors carry the whole effect of food, and a "
                "meal which no study gave rests on them (influence medium); the "
                "label asks for a consistent intake with respect to food, so the "
                "fed state shifts the trough a patient is dosed on (consequence "
                "medium). Both factors are fitted to the one study which gives a "
                "fed and a fasted arm, and the fed arm of BasaDenes2019 is a "
                "limitation, its formulation being a nano-amorphous powder, so "
                "this COU has no validation datum and reaches no verdict. The "
                "minimum is not lowered: it needs a second fed study of the "
                "Rapamune formulation."
            ),
        ),
    ),
    limitations=(
        Evidence(
            "limitations",
            EvidenceRole.LIMITATION,
            named_filter(LIMITATION_VALIDATION),
            "rapamycin data of a formulation, a population or a process which "
            "the model does not describe: the nano-amorphous powder of "
            "BasaDenes2019 (2 to 6 times the exposure per dose of Rapamune), the "
            "total radioactivity of Leung2006 (the blood to plasma ratio of the "
            "metabolites is an assumption), the CYP3A5 genotype groups of "
            "Renders2007 and the mixed genotypes of Wang2014 (renal transplant "
            "patients whose doses are estimated from dose normalised values), the "
            "obese patients after a gastric bypass of Rogers2008 (no bypass in "
            "the model) and the severe cirrhosis of Zimmerman2008 (Child-Pugh C, "
            "the shared cirrhosis model)",
        ),
    ),
    notes=(
        "Not claimed: the CYP3A5 genotype (its data are a limitation, the "
        "transplant patients of Renders2007 and Wang2014, and the groups of "
        "Zhang2017 are aggregates which the fit uses one by one to derive the "
        "activity of CYP3A4 *1G), hepatic impairment (the Child-Pugh C arm of "
        "Zimmerman2008 is a limitation), the gastric bypass, the total "
        "radioactivity and the metabolites in blood, and the repeated doses of "
        "the transplant patients beyond the description, whose arms carry "
        "cyclosporine and are claimed as an interaction instead. The clearance "
        "and the bioavailability are not separated, no study being intravenous, "
        "which bounds every COU of this model. The open points of rapamycin are "
        "in its TODO.md."
    ),
    variability=VARIABILITY,
)
