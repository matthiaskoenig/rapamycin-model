# Rapamycin body model

Model `rapamycin_body`, SBML Level 3 Version 2, read from rapamycin\_body\_flat.xml, written by sbmlsim-core 0.91.0.

Physiologically based pharmacokinetic (PBPK) model rapamycin (body model)

Whole-body physiologically based pharmacokinetic (PBPK) model of rapamycin (sirolimus) and its metabolites, built with the PBPK library pkpdsim.pbpk: the dissolution and the absorption of rapamycin in the intestine, its first pass metabolism by CYP3A4 and CYP3A5 in the permeability-limited gut wall with the efflux by ABCB1, its metabolism in the liver, its distribution into the tissues with a slow deep pool, and the excretion of the metabolites into the bile and the urine, with the effects of the inhibitors and inducers of CYP3A, of the CYP3A5 genotype, of cirrhosis and of renal impairment. The readouts are the whole-blood and plasma concentrations of the arm vein and the amounts in urine and feces.

The content of this model has been carefully created in a manual research effort.

Terms of use

Copyright © 2026 Matthias König.

This work is licensed under a Creative Commons Attribution-ShareAlike 4.0 International License.

Redistribution and use of any part of this model, with or without modification, are permitted provided that the following conditions are met:

Redistributions of this SBML file must retain the above copyright notice, this list of conditions and the following disclaimer.

Redistributions in a different form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

This model is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.

## Units

| Time | Substance | Extent | Volume | Area | Length |
| --- | --- | --- | --- | --- | --- |
| min | mmol | mmol | l | m<sup>2</sup> | m |

## Compartments

| Symbol | Id | Name | Size | Unit | Constant |
| --- | --- | --- | --- | --- | :---: |
| $\mathrm{Var}_{\mathrm{pl}}$ | `Var_pl` | arterial plasma | $1$ | l | ✓ |
| $\mathrm{Var}_{\mathrm{bc}}$ | `Var_bc` | arterial blood cells | $1$ | l | ✓ |
| $\mathrm{Var}_{\mathrm{pl\_rap}}$ | `Var_pl_rap` | plasma-equivalent capacity V\*BP of rap, arterial pool | $1$ | l | ✓ |
| $\mathrm{Var}_{\mathrm{pl\_rap\_m}}$ | `Var_pl_rap_m` | plasma-equivalent capacity V\*BP of rap\_m, arterial pool | $1$ | l | ✓ |
| $\mathrm{Vve}_{\mathrm{pl}}$ | `Vve_pl` | venous plasma | $1$ | l | ✓ |
| $\mathrm{Vve}_{\mathrm{bc}}$ | `Vve_bc` | venous blood cells | $1$ | l | ✓ |
| $\mathrm{Vve}_{\mathrm{pl\_rap}}$ | `Vve_pl_rap` | plasma-equivalent capacity V\*BP of rap, venous pool | $1$ | l | ✓ |
| $\mathrm{Vve}_{\mathrm{pl\_rap\_m}}$ | `Vve_pl_rap_m` | plasma-equivalent capacity V\*BP of rap\_m, venous pool | $1$ | l | ✓ |
| $\mathrm{Vpo}_{\mathrm{pl}}$ | `Vpo_pl` | portal plasma | $1$ | l | ✓ |
| $\mathrm{Vpo}_{\mathrm{bc}}$ | `Vpo_bc` | portal blood cells | $1$ | l | ✓ |
| $\mathrm{Vpo}_{\mathrm{pl\_rap}}$ | `Vpo_pl_rap` | plasma-equivalent capacity V\*BP of rap, portal pool | $1$ | l | ✓ |
| $\mathrm{Vpo}_{\mathrm{pl\_rap\_m}}$ | `Vpo_pl_rap_m` | plasma-equivalent capacity V\*BP of rap\_m, portal pool | $1$ | l | ✓ |
| $\mathrm{Vurine}$ | `Vurine` | urine | $1$ | l | ✓ |
| $\mathrm{Vfeces}$ | `Vfeces` | feces | $1$ | l | ✓ |
| $\mathrm{Vbile}$ | `Vbile` | bile | $0.058$ | l | ✓ |
| $\mathrm{LU}_{\mathrm{\_Vpl}}$ | `LU__Vpl` | plasma lung | $1$ | l | ✓ |
| $\mathrm{LU}_{\mathrm{\_Vti}}$ | `LU__Vti` | tissue lung | $1$ | l | ✓ |
| $\mathrm{LU}_{\mathrm{\_Vpl\_rap}}$ | `LU__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, lung | $1$ | l | ✓ |
| $\mathrm{LU}_{\mathrm{\_Vpl\_rap\_m}}$ | `LU__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, lung | $1$ | l | ✓ |
| $\mathrm{HE}_{\mathrm{\_Vpl}}$ | `HE__Vpl` | plasma heart | $1$ | l | ✓ |
| $\mathrm{HE}_{\mathrm{\_Vti}}$ | `HE__Vti` | tissue heart | $1$ | l | ✓ |
| $\mathrm{HE}_{\mathrm{\_Vpl\_rap}}$ | `HE__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, heart | $1$ | l | ✓ |
| $\mathrm{HE}_{\mathrm{\_Vpl\_rap\_m}}$ | `HE__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, heart | $1$ | l | ✓ |
| $\mathrm{BR}_{\mathrm{\_Vpl}}$ | `BR__Vpl` | plasma brain | $1$ | l | ✓ |
| $\mathrm{BR}_{\mathrm{\_Vti}}$ | `BR__Vti` | tissue brain | $1$ | l | ✓ |
| $\mathrm{BR}_{\mathrm{\_Vpl\_rap}}$ | `BR__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, brain | $1$ | l | ✓ |
| $\mathrm{BR}_{\mathrm{\_Vpl\_rap\_m}}$ | `BR__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, brain | $1$ | l | ✓ |
| $\mathrm{LI}_{\mathrm{\_Vpl}}$ | `LI__Vpl` | plasma liver | $1$ | l | ✓ |
| $\mathrm{LI}_{\mathrm{\_Vis}}$ | `LI__Vis` | interstitium liver | $1$ | l | ✓ |
| $\mathrm{LI}_{\mathrm{\_Vic}}$ | `LI__Vic` | intracellular space liver | $1$ | l | ✓ |
| $\mathrm{LI}_{\mathrm{\_Vti}}$ | `LI__Vti` | tissue liver | $1$ | l | ✓ |
| $\mathrm{LI}_{\mathrm{\_Vpl\_rap}}$ | `LI__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, liver | $1$ | l | ✓ |
| $\mathrm{LI}_{\mathrm{\_Vpl\_rap\_m}}$ | `LI__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, liver | $1$ | l | ✓ |
| $\mathrm{KI}_{\mathrm{\_Vpl}}$ | `KI__Vpl` | plasma kidney | $1$ | l | ✓ |
| $\mathrm{KI}_{\mathrm{\_Vti}}$ | `KI__Vti` | tissue kidney | $1$ | l | ✓ |
| $\mathrm{KI}_{\mathrm{\_Vpl\_rap}}$ | `KI__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, kidney | $1$ | l | ✓ |
| $\mathrm{KI}_{\mathrm{\_Vpl\_rap\_m}}$ | `KI__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, kidney | $1$ | l | ✓ |
| $\mathrm{ST}_{\mathrm{\_Vpl}}$ | `ST__Vpl` | plasma stomach | $1$ | l | ✓ |
| $\mathrm{ST}_{\mathrm{\_Vti}}$ | `ST__Vti` | tissue stomach | $1$ | l | ✓ |
| $\mathrm{ST}_{\mathrm{\_Vpl\_rap}}$ | `ST__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, stomach | $1$ | l | ✓ |
| $\mathrm{ST}_{\mathrm{\_Vpl\_rap\_m}}$ | `ST__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, stomach | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vpl}}$ | `GU__Vpl` | plasma small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vti}}$ | `GU__Vti` | tissue small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vti\_wall}}$ | `GU__Vti_wall` | tissue without the mucosa small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_st}}$ | `GU__Vlumen_st` | lumen stomach | $0.028$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_du}}$ | `GU__Vlumen_du` | lumen duodenum | $0.007819$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}$ | `GU__Vlumen_jej1` | lumen upper jejunum | $0.01955$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}$ | `GU__Vlumen_jej2` | lumen lower jejunum | $0.01955$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}$ | `GU__Vlumen_ile1` | lumen upper ileum | $0.02904$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}$ | `GU__Vlumen_ile2` | lumen lower ileum | $0.02904$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}$ | `GU__Vlumen_cae` | lumen caecum | $0.002093$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}$ | `GU__Vlumen_asc` | lumen colon ascendens | $0.002093$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}$ | `GU__Vlumen_tra` | lumen colon transversum | $0.002111$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_des}}$ | `GU__Vlumen_des` | lumen colon descendens | $0.002111$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}$ | `GU__Vlumen_sig` | lumen colon sigmoid | $0.002296$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}$ | `GU__Vlumen_rec` | lumen rectum | $0.002296$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_du}}$ | `GU__Vmu_du` | mucosa duodenum small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_jej1}}$ | `GU__Vmu_jej1` | mucosa upper jejunum small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_jej2}}$ | `GU__Vmu_jej2` | mucosa lower jejunum small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_ile1}}$ | `GU__Vmu_ile1` | mucosa upper ileum small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_ile2}}$ | `GU__Vmu_ile2` | mucosa lower ileum small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_cae}}$ | `GU__Vmu_cae` | mucosa caecum small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_asc}}$ | `GU__Vmu_asc` | mucosa colon ascendens small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_tra}}$ | `GU__Vmu_tra` | mucosa colon transversum small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_des}}$ | `GU__Vmu_des` | mucosa colon descendens small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_sig}}$ | `GU__Vmu_sig` | mucosa colon sigmoid small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_rec}}$ | `GU__Vmu_rec` | mucosa rectum small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vpl\_rap}}$ | `GU__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, small intestine | $1$ | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vpl\_rap\_m}}$ | `GU__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, small intestine | $1$ | l | ✓ |
| $\mathrm{SP}_{\mathrm{\_Vpl}}$ | `SP__Vpl` | plasma spleen | $1$ | l | ✓ |
| $\mathrm{SP}_{\mathrm{\_Vti}}$ | `SP__Vti` | tissue spleen | $1$ | l | ✓ |
| $\mathrm{SP}_{\mathrm{\_Vpl\_rap}}$ | `SP__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, spleen | $1$ | l | ✓ |
| $\mathrm{SP}_{\mathrm{\_Vpl\_rap\_m}}$ | `SP__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, spleen | $1$ | l | ✓ |
| $\mathrm{PA}_{\mathrm{\_Vpl}}$ | `PA__Vpl` | plasma pancreas | $1$ | l | ✓ |
| $\mathrm{PA}_{\mathrm{\_Vti}}$ | `PA__Vti` | tissue pancreas | $1$ | l | ✓ |
| $\mathrm{PA}_{\mathrm{\_Vpl\_rap}}$ | `PA__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, pancreas | $1$ | l | ✓ |
| $\mathrm{PA}_{\mathrm{\_Vpl\_rap\_m}}$ | `PA__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, pancreas | $1$ | l | ✓ |
| $\mathrm{MU}_{\mathrm{\_Vpl}}$ | `MU__Vpl` | plasma muscle | $1$ | l | ✓ |
| $\mathrm{MU}_{\mathrm{\_Vti}}$ | `MU__Vti` | tissue muscle | $1$ | l | ✓ |
| $\mathrm{MU}_{\mathrm{\_Vpl\_rap}}$ | `MU__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, muscle | $1$ | l | ✓ |
| $\mathrm{MU}_{\mathrm{\_Vpl\_rap\_m}}$ | `MU__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, muscle | $1$ | l | ✓ |
| $\mathrm{SK}_{\mathrm{\_Vpl}}$ | `SK__Vpl` | plasma skin | $1$ | l | ✓ |
| $\mathrm{SK}_{\mathrm{\_Vti}}$ | `SK__Vti` | tissue skin | $1$ | l | ✓ |
| $\mathrm{SK}_{\mathrm{\_Vpl\_rap}}$ | `SK__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, skin | $1$ | l | ✓ |
| $\mathrm{SK}_{\mathrm{\_Vpl\_rap\_m}}$ | `SK__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, skin | $1$ | l | ✓ |
| $\mathrm{AD}_{\mathrm{\_Vpl}}$ | `AD__Vpl` | plasma adipose | $1$ | l | ✓ |
| $\mathrm{AD}_{\mathrm{\_Vti}}$ | `AD__Vti` | tissue adipose | $1$ | l | ✓ |
| $\mathrm{AD}_{\mathrm{\_Vpl\_rap}}$ | `AD__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, adipose | $1$ | l | ✓ |
| $\mathrm{AD}_{\mathrm{\_Vpl\_rap\_m}}$ | `AD__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, adipose | $1$ | l | ✓ |
| $\mathrm{BO}_{\mathrm{\_Vpl}}$ | `BO__Vpl` | plasma bone | $1$ | l | ✓ |
| $\mathrm{BO}_{\mathrm{\_Vti}}$ | `BO__Vti` | tissue bone | $1$ | l | ✓ |
| $\mathrm{BO}_{\mathrm{\_Vpl\_rap}}$ | `BO__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, bone | $1$ | l | ✓ |
| $\mathrm{BO}_{\mathrm{\_Vpl\_rap\_m}}$ | `BO__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, bone | $1$ | l | ✓ |
| $\mathrm{GO}_{\mathrm{\_Vpl}}$ | `GO__Vpl` | plasma gonads | $1$ | l | ✓ |
| $\mathrm{GO}_{\mathrm{\_Vti}}$ | `GO__Vti` | tissue gonads | $1$ | l | ✓ |
| $\mathrm{GO}_{\mathrm{\_Vpl\_rap}}$ | `GO__Vpl_rap` | plasma-equivalent capacity V\*f\_vas\*BP of rap, gonads | $1$ | l | ✓ |
| $\mathrm{GO}_{\mathrm{\_Vpl\_rap\_m}}$ | `GO__Vpl_rap_m` | plasma-equivalent capacity V\*f\_vas\*BP of rap\_m, gonads | $1$ | l | ✓ |

## Species

| Symbol | Id | Name | Compartment | Value | Unit | Properties |
| --- | --- | --- | --- | --- | --- | --- |
| $\mathrm{Car}_{\mathrm{rap}}$ | `Car_rap` | rapamycin (arterial plasma) | $\mathrm{Var}_{\mathrm{pl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Car}_{\mathrm{rap\_m}}$ | `Car_rap_m` | rapamycin metabolites (arterial plasma) | $\mathrm{Var}_{\mathrm{pl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cve}_{\mathrm{rap}}$ | `Cve_rap` | rapamycin (venous plasma) | $\mathrm{Vve}_{\mathrm{pl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cve}_{\mathrm{rap\_m}}$ | `Cve_rap_m` | rapamycin metabolites (venous plasma) | $\mathrm{Vve}_{\mathrm{pl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cpo}_{\mathrm{rap}}$ | `Cpo_rap` | rapamycin (portal plasma) | $\mathrm{Vpo}_{\mathrm{pl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Cpo}_{\mathrm{rap\_m}}$ | `Cpo_rap_m` | rapamycin metabolites (portal plasma) | $\mathrm{Vpo}_{\mathrm{pl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{Aurine}_{\mathrm{rap}}$ | `Aurine_rap` | rapamycin (urine) | $\mathrm{Vurine}$ | $0$ | mmol | amount |
| $\mathrm{Afeces}_{\mathrm{rap}}$ | `Afeces_rap` | rapamycin (feces) | $\mathrm{Vfeces}$ | $0$ | mmol | amount |
| $\mathrm{Cbile}_{\mathrm{rap}}$ | `Cbile_rap` | rapamycin (bile) | $\mathrm{Vbile}$ | $0$ | mmol/l | concentration |
| $\mathrm{Aurine}_{\mathrm{rap\_m}}$ | `Aurine_rap_m` | rapamycin metabolites (urine) | $\mathrm{Vurine}$ | $0$ | mmol | amount |
| $\mathrm{Afeces}_{\mathrm{rap\_m}}$ | `Afeces_rap_m` | rapamycin metabolites (feces) | $\mathrm{Vfeces}$ | $0$ | mmol | amount |
| $\mathrm{Cbile}_{\mathrm{rap\_m}}$ | `Cbile_rap_m` | rapamycin metabolites (bile) | $\mathrm{Vbile}$ | $0$ | mmol/l | concentration |
| $\mathrm{LU}_{\mathrm{\_Cpl\_rap}}$ | `LU__Cpl_rap` | rapamycin (plasma, lung) | $\mathrm{LU}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LU}_{\mathrm{\_Cti\_rap}}$ | `LU__Cti_rap` | rapamycin (tissue, lung) | $\mathrm{LU}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LU}_{\mathrm{\_Cpl\_rap\_m}}$ | `LU__Cpl_rap_m` | rapamycin metabolites (plasma, lung) | $\mathrm{LU}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{HE}_{\mathrm{\_Cpl\_rap}}$ | `HE__Cpl_rap` | rapamycin (plasma, heart) | $\mathrm{HE}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{HE}_{\mathrm{\_Cti\_rap}}$ | `HE__Cti_rap` | rapamycin (tissue, heart) | $\mathrm{HE}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{HE}_{\mathrm{\_Cpl\_rap\_m}}$ | `HE__Cpl_rap_m` | rapamycin metabolites (plasma, heart) | $\mathrm{HE}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{HE}_{\mathrm{\_Cslow\_rap}}$ | `HE__Cslow_rap` | rapamycin (slow pool, heart) | $\mathrm{HE}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BR}_{\mathrm{\_Cpl\_rap}}$ | `BR__Cpl_rap` | rapamycin (plasma, brain) | $\mathrm{BR}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BR}_{\mathrm{\_Cti\_rap}}$ | `BR__Cti_rap` | rapamycin (tissue, brain) | $\mathrm{BR}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BR}_{\mathrm{\_Cpl\_rap\_m}}$ | `BR__Cpl_rap_m` | rapamycin metabolites (plasma, brain) | $\mathrm{BR}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BR}_{\mathrm{\_Cslow\_rap}}$ | `BR__Cslow_rap` | rapamycin (slow pool, brain) | $\mathrm{BR}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cpl\_rap}}$ | `LI__Cpl_rap` | rapamycin (plasma, liver) | $\mathrm{LI}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cti\_rap}}$ | `LI__Cti_rap` | rapamycin (tissue, liver) | $\mathrm{LI}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cpl\_rap\_m}}$ | `LI__Cpl_rap_m` | rapamycin metabolites (plasma, liver) | $\mathrm{LI}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cis\_rap\_m}}$ | `LI__Cis_rap_m` | rapamycin metabolites (interstitial, liver) | $\mathrm{LI}_{\mathrm{\_Vis}}$ | $0$ | mmol/l | concentration |
| $\mathrm{LI}_{\mathrm{\_Cic\_rap\_m}}$ | `LI__Cic_rap_m` | rapamycin metabolites (intracellular, liver) | $\mathrm{LI}_{\mathrm{\_Vic}}$ | $0$ | mmol/l | concentration |
| $\mathrm{KI}_{\mathrm{\_Cpl\_rap}}$ | `KI__Cpl_rap` | rapamycin (plasma, kidney) | $\mathrm{KI}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{KI}_{\mathrm{\_Cti\_rap}}$ | `KI__Cti_rap` | rapamycin (tissue, kidney) | $\mathrm{KI}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{KI}_{\mathrm{\_Cpl\_rap\_m}}$ | `KI__Cpl_rap_m` | rapamycin metabolites (plasma, kidney) | $\mathrm{KI}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{ST}_{\mathrm{\_Cpl\_rap}}$ | `ST__Cpl_rap` | rapamycin (plasma, stomach) | $\mathrm{ST}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{ST}_{\mathrm{\_Cti\_rap}}$ | `ST__Cti_rap` | rapamycin (tissue, stomach) | $\mathrm{ST}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{ST}_{\mathrm{\_Cpl\_rap\_m}}$ | `ST__Cpl_rap_m` | rapamycin metabolites (plasma, stomach) | $\mathrm{ST}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cpl\_rap}}$ | `GU__Cpl_rap` | rapamycin (plasma, small intestine) | $\mathrm{GU}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cti\_rap}}$ | `GU__Cti_rap` | rapamycin (tissue, small intestine) | $\mathrm{GU}_{\mathrm{\_Vti\_wall}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}}$ | `GU__Cmu_du_rap` | rapamycin (mucosa duodenum) | $\mathrm{GU}_{\mathrm{\_Vmu\_du}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}}$ | `GU__Cmu_jej1_rap` | rapamycin (mucosa upper jejunum) | $\mathrm{GU}_{\mathrm{\_Vmu\_jej1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}}$ | `GU__Cmu_jej2_rap` | rapamycin (mucosa lower jejunum) | $\mathrm{GU}_{\mathrm{\_Vmu\_jej2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}}$ | `GU__Cmu_ile1_rap` | rapamycin (mucosa upper ileum) | $\mathrm{GU}_{\mathrm{\_Vmu\_ile1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}}$ | `GU__Cmu_ile2_rap` | rapamycin (mucosa lower ileum) | $\mathrm{GU}_{\mathrm{\_Vmu\_ile2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap}}$ | `GU__Cmu_cae_rap` | rapamycin (mucosa caecum) | $\mathrm{GU}_{\mathrm{\_Vmu\_cae}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap}}$ | `GU__Cmu_asc_rap` | rapamycin (mucosa colon ascendens) | $\mathrm{GU}_{\mathrm{\_Vmu\_asc}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap}}$ | `GU__Cmu_tra_rap` | rapamycin (mucosa colon transversum) | $\mathrm{GU}_{\mathrm{\_Vmu\_tra}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_des\_rap}}$ | `GU__Cmu_des_rap` | rapamycin (mucosa colon descendens) | $\mathrm{GU}_{\mathrm{\_Vmu\_des}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap}}$ | `GU__Cmu_sig_rap` | rapamycin (mucosa colon sigmoid) | $\mathrm{GU}_{\mathrm{\_Vmu\_sig}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap}}$ | `GU__Cmu_rec_rap` | rapamycin (mucosa rectum) | $\mathrm{GU}_{\mathrm{\_Vmu\_rec}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_st\_rap}}$ | `GU__Clumen_st_rap` | rapamycin (lumen stomach) | $\mathrm{GU}_{\mathrm{\_Vlumen\_st}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}}$ | `GU__Clumen_du_rap` | rapamycin (lumen duodenum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_du}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}}$ | `GU__Clumen_jej1_rap` | rapamycin (lumen upper jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}}$ | `GU__Clumen_jej2_rap` | rapamycin (lumen lower jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}}$ | `GU__Clumen_ile1_rap` | rapamycin (lumen upper ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}}$ | `GU__Clumen_ile2_rap` | rapamycin (lumen lower ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap}}$ | `GU__Clumen_cae_rap` | rapamycin (lumen caecum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap}}$ | `GU__Clumen_asc_rap` | rapamycin (lumen colon ascendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap}}$ | `GU__Clumen_tra_rap` | rapamycin (lumen colon transversum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_des\_rap}}$ | `GU__Clumen_des_rap` | rapamycin (lumen colon descendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_des}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap}}$ | `GU__Clumen_sig_rap` | rapamycin (lumen colon sigmoid) | $\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap}}$ | `GU__Clumen_rec_rap` | rapamycin (lumen rectum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Asolid\_du\_rap}}$ | `GU__Asolid_du_rap` | rapamycin (undissolved, lumen duodenum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_du}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_rap}}$ | `GU__Asolid_jej1_rap` | rapamycin (undissolved, lumen upper jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_rap}}$ | `GU__Asolid_jej2_rap` | rapamycin (undissolved, lumen lower jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_rap}}$ | `GU__Asolid_ile1_rap` | rapamycin (undissolved, lumen upper ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_rap}}$ | `GU__Asolid_ile2_rap` | rapamycin (undissolved, lumen lower ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_cae\_rap}}$ | `GU__Asolid_cae_rap` | rapamycin (undissolved, lumen caecum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_asc\_rap}}$ | `GU__Asolid_asc_rap` | rapamycin (undissolved, lumen colon ascendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_tra\_rap}}$ | `GU__Asolid_tra_rap` | rapamycin (undissolved, lumen colon transversum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_des\_rap}}$ | `GU__Asolid_des_rap` | rapamycin (undissolved, lumen colon descendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_des}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_sig\_rap}}$ | `GU__Asolid_sig_rap` | rapamycin (undissolved, lumen colon sigmoid) | $\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Asolid\_rec\_rap}}$ | `GU__Asolid_rec_rap` | rapamycin (undissolved, lumen rectum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}$ | $0$ | mmol | amount |
| $\mathrm{GU}_{\mathrm{\_Cpl\_rap\_m}}$ | `GU__Cpl_rap_m` | rapamycin metabolites (plasma, small intestine) | $\mathrm{GU}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}}$ | `GU__Cmu_du_rap_m` | rapamycin metabolites (mucosa duodenum) | $\mathrm{GU}_{\mathrm{\_Vmu\_du}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}}$ | `GU__Cmu_jej1_rap_m` | rapamycin metabolites (mucosa upper jejunum) | $\mathrm{GU}_{\mathrm{\_Vmu\_jej1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}}$ | `GU__Cmu_jej2_rap_m` | rapamycin metabolites (mucosa lower jejunum) | $\mathrm{GU}_{\mathrm{\_Vmu\_jej2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}}$ | `GU__Cmu_ile1_rap_m` | rapamycin metabolites (mucosa upper ileum) | $\mathrm{GU}_{\mathrm{\_Vmu\_ile1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}}$ | `GU__Cmu_ile2_rap_m` | rapamycin metabolites (mucosa lower ileum) | $\mathrm{GU}_{\mathrm{\_Vmu\_ile2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap\_m}}$ | `GU__Cmu_cae_rap_m` | rapamycin metabolites (mucosa caecum) | $\mathrm{GU}_{\mathrm{\_Vmu\_cae}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap\_m}}$ | `GU__Cmu_asc_rap_m` | rapamycin metabolites (mucosa colon ascendens) | $\mathrm{GU}_{\mathrm{\_Vmu\_asc}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap\_m}}$ | `GU__Cmu_tra_rap_m` | rapamycin metabolites (mucosa colon transversum) | $\mathrm{GU}_{\mathrm{\_Vmu\_tra}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_des\_rap\_m}}$ | `GU__Cmu_des_rap_m` | rapamycin metabolites (mucosa colon descendens) | $\mathrm{GU}_{\mathrm{\_Vmu\_des}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap\_m}}$ | `GU__Cmu_sig_rap_m` | rapamycin metabolites (mucosa colon sigmoid) | $\mathrm{GU}_{\mathrm{\_Vmu\_sig}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap\_m}}$ | `GU__Cmu_rec_rap_m` | rapamycin metabolites (mucosa rectum) | $\mathrm{GU}_{\mathrm{\_Vmu\_rec}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_st\_rap\_m}}$ | `GU__Clumen_st_rap_m` | rapamycin metabolites (lumen stomach) | $\mathrm{GU}_{\mathrm{\_Vlumen\_st}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_du\_rap\_m}}$ | `GU__Clumen_du_rap_m` | rapamycin metabolites (lumen duodenum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_du}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap\_m}}$ | `GU__Clumen_jej1_rap_m` | rapamycin metabolites (lumen upper jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap\_m}}$ | `GU__Clumen_jej2_rap_m` | rapamycin metabolites (lumen lower jejunum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap\_m}}$ | `GU__Clumen_ile1_rap_m` | rapamycin metabolites (lumen upper ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap\_m}}$ | `GU__Clumen_ile2_rap_m` | rapamycin metabolites (lumen lower ileum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap\_m}}$ | `GU__Clumen_cae_rap_m` | rapamycin metabolites (lumen caecum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap\_m}}$ | `GU__Clumen_asc_rap_m` | rapamycin metabolites (lumen colon ascendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap\_m}}$ | `GU__Clumen_tra_rap_m` | rapamycin metabolites (lumen colon transversum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_des\_rap\_m}}$ | `GU__Clumen_des_rap_m` | rapamycin metabolites (lumen colon descendens) | $\mathrm{GU}_{\mathrm{\_Vlumen\_des}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap\_m}}$ | `GU__Clumen_sig_rap_m` | rapamycin metabolites (lumen colon sigmoid) | $\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap\_m}}$ | `GU__Clumen_rec_rap_m` | rapamycin metabolites (lumen rectum) | $\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SP}_{\mathrm{\_Cpl\_rap}}$ | `SP__Cpl_rap` | rapamycin (plasma, spleen) | $\mathrm{SP}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SP}_{\mathrm{\_Cti\_rap}}$ | `SP__Cti_rap` | rapamycin (tissue, spleen) | $\mathrm{SP}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SP}_{\mathrm{\_Cpl\_rap\_m}}$ | `SP__Cpl_rap_m` | rapamycin metabolites (plasma, spleen) | $\mathrm{SP}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{PA}_{\mathrm{\_Cpl\_rap}}$ | `PA__Cpl_rap` | rapamycin (plasma, pancreas) | $\mathrm{PA}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{PA}_{\mathrm{\_Cti\_rap}}$ | `PA__Cti_rap` | rapamycin (tissue, pancreas) | $\mathrm{PA}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{PA}_{\mathrm{\_Cpl\_rap\_m}}$ | `PA__Cpl_rap_m` | rapamycin metabolites (plasma, pancreas) | $\mathrm{PA}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{MU}_{\mathrm{\_Cpl\_rap}}$ | `MU__Cpl_rap` | rapamycin (plasma, muscle) | $\mathrm{MU}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{MU}_{\mathrm{\_Cti\_rap}}$ | `MU__Cti_rap` | rapamycin (tissue, muscle) | $\mathrm{MU}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{MU}_{\mathrm{\_Cpl\_rap\_m}}$ | `MU__Cpl_rap_m` | rapamycin metabolites (plasma, muscle) | $\mathrm{MU}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{MU}_{\mathrm{\_Cslow\_rap}}$ | `MU__Cslow_rap` | rapamycin (slow pool, muscle) | $\mathrm{MU}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SK}_{\mathrm{\_Cpl\_rap}}$ | `SK__Cpl_rap` | rapamycin (plasma, skin) | $\mathrm{SK}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SK}_{\mathrm{\_Cti\_rap}}$ | `SK__Cti_rap` | rapamycin (tissue, skin) | $\mathrm{SK}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SK}_{\mathrm{\_Cpl\_rap\_m}}$ | `SK__Cpl_rap_m` | rapamycin metabolites (plasma, skin) | $\mathrm{SK}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{SK}_{\mathrm{\_Cslow\_rap}}$ | `SK__Cslow_rap` | rapamycin (slow pool, skin) | $\mathrm{SK}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{AD}_{\mathrm{\_Cpl\_rap}}$ | `AD__Cpl_rap` | rapamycin (plasma, adipose) | $\mathrm{AD}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{AD}_{\mathrm{\_Cti\_rap}}$ | `AD__Cti_rap` | rapamycin (tissue, adipose) | $\mathrm{AD}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{AD}_{\mathrm{\_Cpl\_rap\_m}}$ | `AD__Cpl_rap_m` | rapamycin metabolites (plasma, adipose) | $\mathrm{AD}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{AD}_{\mathrm{\_Cslow\_rap}}$ | `AD__Cslow_rap` | rapamycin (slow pool, adipose) | $\mathrm{AD}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BO}_{\mathrm{\_Cpl\_rap}}$ | `BO__Cpl_rap` | rapamycin (plasma, bone) | $\mathrm{BO}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BO}_{\mathrm{\_Cti\_rap}}$ | `BO__Cti_rap` | rapamycin (tissue, bone) | $\mathrm{BO}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BO}_{\mathrm{\_Cpl\_rap\_m}}$ | `BO__Cpl_rap_m` | rapamycin metabolites (plasma, bone) | $\mathrm{BO}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{BO}_{\mathrm{\_Cslow\_rap}}$ | `BO__Cslow_rap` | rapamycin (slow pool, bone) | $\mathrm{BO}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GO}_{\mathrm{\_Cpl\_rap}}$ | `GO__Cpl_rap` | rapamycin (plasma, gonads) | $\mathrm{GO}_{\mathrm{\_Vpl\_rap}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GO}_{\mathrm{\_Cti\_rap}}$ | `GO__Cti_rap` | rapamycin (tissue, gonads) | $\mathrm{GO}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GO}_{\mathrm{\_Cpl\_rap\_m}}$ | `GO__Cpl_rap_m` | rapamycin metabolites (plasma, gonads) | $\mathrm{GO}_{\mathrm{\_Vpl\_rap\_m}}$ | $0$ | mmol/l | concentration |
| $\mathrm{GO}_{\mathrm{\_Cslow\_rap}}$ | `GO__Cslow_rap` | rapamycin (slow pool, gonads) | $\mathrm{GO}_{\mathrm{\_Vti}}$ | $0$ | mmol/l | concentration |

## Parameters

| Symbol | Id | Name | Value | Unit | Constant |
| --- | --- | --- | --- | --- | :---: |
| $\mathrm{BW}$ | `BW` | body weight \[kg\] | $73$ | kg | ✓ |
| $\mathrm{HEIGHT}$ | `HEIGHT` | height \[cm\] | $176$ | cm | ✓ |
| $f_{\mathrm{renal\_function}}$ | `f_renal_function` | renal function | $1$ | \- | ✓ |
| $f_{\mathrm{cardiac\_function}}$ | `f_cardiac_function` | cardiac function | $1$ | \- | ✓ |
| $f_{\mathrm{shunt}}$ | `f_shunt` | portosystemic shunt | $0$ | \- | ✓ |
| $f_{\mathrm{functional}}$ | `f_functional` | functional liver fraction | $1$ | \- | ✓ |
| $\mathrm{BW}_{\mathrm{ref}}$ | `BW_ref` | reference body weight \[kg\] | $73$ | kg | ✓ |
| $\mathrm{HEIGHT}_{\mathrm{ref}}$ | `HEIGHT_ref` | reference height \[cm\] | $176$ | cm | ✓ |
| $\mathrm{BSA}_{\mathrm{ref}}$ | `BSA_ref` | reference body surface area \[m2\] |  | m<sup>2</sup> | ✓ |
| $\mathrm{fage}_{\mathrm{FFM}}$ | `fage_FFM` | age factor fat-free mass | $1$ | \- | ✓ |
| $\mathrm{FFM}_{\mathrm{ref}}$ | `FFM_ref` | reference fat-free mass \[kg\] |  | kg | ✓ |
| $\mathrm{CO}_{\mathrm{ref}}$ | `CO_ref` | reference cardiac output \[l/min\] | $6.5$ | l/min | ✓ |
| $\mathrm{GFR}_{\mathrm{ref}}$ | `GFR_ref` | reference glomerular filtration rate \[l/min\] | $0.125$ | l/min | ✓ |
| $\mathrm{Vblood}_{\mathrm{ref}}$ | `Vblood_ref` | reference blood volume \[l\] | $5.3$ | l | ✓ |
| $\mathrm{fage}_{\mathrm{HCT}}$ | `fage_HCT` | age factor hematocrit | $1$ | \- | ✓ |
| $\mathrm{HCT}_{\mathrm{ref}}$ | `HCT_ref` | reference hematocrit |  | \- | ✓ |
| $\mathrm{HCT}$ | `HCT` | hematocrit |  | \- | ✓ |
| $\mathrm{Mlu}_{\mathrm{ref}}$ | `Mlu_ref` | reference tissue mass lung \[kg\] | $0.5$ | kg | ✓ |
| $\mathrm{Mhe}_{\mathrm{ref}}$ | `Mhe_ref` | reference tissue mass heart \[kg\] | $0.33$ | kg | ✓ |
| $\mathrm{Mbr}_{\mathrm{ref}}$ | `Mbr_ref` | reference tissue mass brain \[kg\] | $1.45$ | kg | ✓ |
| $\mathrm{Mli}_{\mathrm{ref}}$ | `Mli_ref` | reference tissue mass liver \[kg\] | $1.8$ | kg | ✓ |
| $\mathrm{Mki}_{\mathrm{ref}}$ | `Mki_ref` | reference tissue mass kidney \[kg\] | $0.31$ | kg | ✓ |
| $\mathrm{Mst}_{\mathrm{ref}}$ | `Mst_ref` | reference tissue mass stomach \[kg\] | $0.15$ | kg | ✓ |
| $\mathrm{Msi}_{\mathrm{ref}}$ | `Msi_ref` | reference tissue mass small intestine \[kg\] | $0.65$ | kg | ✓ |
| $\mathrm{Mla}_{\mathrm{ref}}$ | `Mla_ref` | reference tissue mass large intestine \[kg\] | $0.37$ | kg | ✓ |
| $\mathrm{Msp}_{\mathrm{ref}}$ | `Msp_ref` | reference tissue mass spleen \[kg\] | $0.15$ | kg | ✓ |
| $\mathrm{Mpa}_{\mathrm{ref}}$ | `Mpa_ref` | reference tissue mass pancreas \[kg\] | $0.14$ | kg | ✓ |
| $\mathrm{Mmu}_{\mathrm{ref}}$ | `Mmu_ref` | reference tissue mass muscle \[kg\] | $29$ | kg | ✓ |
| $\mathrm{Msk}_{\mathrm{ref}}$ | `Msk_ref` | reference tissue mass skin \[kg\] | $3.3$ | kg | ✓ |
| $\mathrm{Mbo}_{\mathrm{ref}}$ | `Mbo_ref` | reference tissue mass bone \[kg\] | $10.5$ | kg | ✓ |
| $\mathrm{Mgo}_{\mathrm{ref}}$ | `Mgo_ref` | reference tissue mass gonads \[kg\] | $0.035$ | kg | ✓ |
| $\mathrm{fage}_{\mathrm{Qbr}}$ | `fage_Qbr` | age factor brain flow | $1$ | \- | ✓ |
| $\mathrm{fage}_{\mathrm{Qli}}$ | `fage_Qli` | age factor liver flow | $1$ | \- | ✓ |
| $\mathrm{fage}_{\mathrm{Qki}}$ | `fage_Qki` | age factor kidney flow | $1$ | \- | ✓ |
| $\mathrm{fage}_{\mathrm{Qrest}}$ | `fage_Qrest` | age factor of the organs besides the brain |  | \- | ✓ |
| $\mathrm{fage}_{\mathrm{Qother}}$ | `fage_Qother` | age factor of the organs without a factor of their own |  | \- | ✓ |
| $\mathrm{fQhe}$ | `fQhe` | blood flow fraction heart |  | \- | ✓ |
| $\mathrm{fQbr}$ | `fQbr` | blood flow fraction brain |  | \- | ✓ |
| $\mathrm{fQli}$ | `fQli` | blood flow fraction liver |  | \- | ✓ |
| $\mathrm{fQki}$ | `fQki` | blood flow fraction kidney |  | \- | ✓ |
| $\mathrm{fQst}$ | `fQst` | blood flow fraction stomach |  | \- | ✓ |
| $\mathrm{fQsi}$ | `fQsi` | blood flow fraction small intestine |  | \- | ✓ |
| $\mathrm{fQla}$ | `fQla` | blood flow fraction large intestine |  | \- | ✓ |
| $\mathrm{fQsp}$ | `fQsp` | blood flow fraction spleen |  | \- | ✓ |
| $\mathrm{fQpa}$ | `fQpa` | blood flow fraction pancreas |  | \- | ✓ |
| $\mathrm{fQmu}$ | `fQmu` | blood flow fraction muscle |  | \- | ✓ |
| $\mathrm{fQsk}$ | `fQsk` | blood flow fraction skin |  | \- | ✓ |
| $\mathrm{fQad}$ | `fQad` | blood flow fraction adipose |  | \- | ✓ |
| $\mathrm{fQbo}$ | `fQbo` | blood flow fraction bone |  | \- | ✓ |
| $\mathrm{fQgo}$ | `fQgo` | blood flow fraction gonads |  | \- | ✓ |
| $\mathrm{fVar}$ | `fVar` | blood fraction arterial pool | $0.105$ | \- | ✓ |
| $\mathrm{fVve}$ | `fVve` | blood fraction venous pool | $0.246772$ | \- | ✓ |
| $\mathrm{fVpo}$ | `fVpo` | blood fraction portal pool | $0.000828$ | \- | ✓ |
| $\mathrm{BMI}$ | `BMI` | body mass index \[kg/m2\] |  | kg/m<sup>2</sup> | ✓ |
| $\mathrm{BSA}$ | `BSA` | body surface area \[m2\] |  | m<sup>2</sup> | ✓ |
| $\mathrm{FFM}$ | `FFM` | fat-free mass \[kg\] |  | kg | ✓ |
| $\mathrm{SV}_{\mathrm{tis}}$ | `SV_tis` | scaling factor of the lean tissues |  | \- | ✓ |
| $\mathrm{Vblood}$ | `Vblood` | blood volume \[l\] |  | l | ✓ |
| $\mathrm{Mlu}$ | `Mlu` | tissue mass lung \[kg\] |  | kg | ✓ |
| $\mathrm{Mhe}$ | `Mhe` | tissue mass heart \[kg\] |  | kg | ✓ |
| $\mathrm{Mbr}$ | `Mbr` | tissue mass brain \[kg\] |  | kg | ✓ |
| $\mathrm{Mli}$ | `Mli` | tissue mass liver \[kg\] |  | kg | ✓ |
| $\mathrm{Mki}$ | `Mki` | tissue mass kidney \[kg\] |  | kg | ✓ |
| $\mathrm{Mst}$ | `Mst` | tissue mass stomach \[kg\] |  | kg | ✓ |
| $\mathrm{Msi}$ | `Msi` | tissue mass small intestine \[kg\] |  | kg | ✓ |
| $\mathrm{Mla}$ | `Mla` | tissue mass large intestine \[kg\] |  | kg | ✓ |
| $\mathrm{Msp}$ | `Msp` | tissue mass spleen \[kg\] |  | kg | ✓ |
| $\mathrm{Mpa}$ | `Mpa` | tissue mass pancreas \[kg\] |  | kg | ✓ |
| $\mathrm{Mmu}$ | `Mmu` | tissue mass muscle \[kg\] |  | kg | ✓ |
| $\mathrm{Msk}$ | `Msk` | tissue mass skin \[kg\] |  | kg | ✓ |
| $\mathrm{Mbo}$ | `Mbo` | tissue mass bone \[kg\] |  | kg | ✓ |
| $\mathrm{Mgo}$ | `Mgo` | tissue mass gonads \[kg\] |  | kg | ✓ |
| $\mathrm{Mlean}$ | `Mlean` | mass of the lean organ tissues \[kg\] |  | kg | ✓ |
| $\mathrm{Mad}$ | `Mad` | tissue mass adipose \[kg\] |  | kg | ✓ |
| $\mathrm{Vlu}$ | `Vlu` | volume lung \[l\] |  | l | ✓ |
| $\mathrm{Vhe}$ | `Vhe` | volume heart \[l\] |  | l | ✓ |
| $\mathrm{Vbr}$ | `Vbr` | volume brain \[l\] |  | l | ✓ |
| $\mathrm{Vli}$ | `Vli` | volume liver \[l\] |  | l | ✓ |
| $\mathrm{Vki}$ | `Vki` | volume kidney \[l\] |  | l | ✓ |
| $\mathrm{Vst}$ | `Vst` | volume stomach \[l\] |  | l | ✓ |
| $\mathrm{Vsi}$ | `Vsi` | volume small intestine \[l\] |  | l | ✓ |
| $\mathrm{Vla}$ | `Vla` | volume large intestine \[l\] |  | l | ✓ |
| $\mathrm{Vsp}$ | `Vsp` | volume spleen \[l\] |  | l | ✓ |
| $\mathrm{Vpa}$ | `Vpa` | volume pancreas \[l\] |  | l | ✓ |
| $\mathrm{Vmu}$ | `Vmu` | volume muscle \[l\] |  | l | ✓ |
| $\mathrm{Vsk}$ | `Vsk` | volume skin \[l\] |  | l | ✓ |
| $\mathrm{Vad}$ | `Vad` | volume adipose \[l\] |  | l | ✓ |
| $\mathrm{Vbo}$ | `Vbo` | volume bone \[l\] |  | l | ✓ |
| $\mathrm{Vgo}$ | `Vgo` | volume gonads \[l\] |  | l | ✓ |
| $\mathrm{Var}$ | `Var` | volume arterial blood \[l\] |  | l | ✓ |
| $\mathrm{Vve}$ | `Vve` | volume venous blood \[l\] |  | l | ✓ |
| $\mathrm{Vpo}$ | `Vpo` | volume portal blood \[l\] |  | l | ✓ |
| $f_{\mathrm{vas\_lu}}$ | `f_vas_lu` | vascular fraction lung |  | \- | ✓ |
| $f_{\mathrm{int\_lu}}$ | `f_int_lu` | interstitial fraction lung |  | \- | ✓ |
| $f_{\mathrm{vas\_he}}$ | `f_vas_he` | vascular fraction heart |  | \- | ✓ |
| $f_{\mathrm{int\_he}}$ | `f_int_he` | interstitial fraction heart |  | \- | ✓ |
| $f_{\mathrm{vas\_br}}$ | `f_vas_br` | vascular fraction brain |  | \- | ✓ |
| $f_{\mathrm{int\_br}}$ | `f_int_br` | interstitial fraction brain |  | \- | ✓ |
| $f_{\mathrm{vas\_li}}$ | `f_vas_li` | vascular fraction liver |  | \- | ✓ |
| $f_{\mathrm{int\_li}}$ | `f_int_li` | interstitial fraction liver |  | \- | ✓ |
| $f_{\mathrm{vas\_ki}}$ | `f_vas_ki` | vascular fraction kidney |  | \- | ✓ |
| $f_{\mathrm{int\_ki}}$ | `f_int_ki` | interstitial fraction kidney |  | \- | ✓ |
| $f_{\mathrm{vas\_st}}$ | `f_vas_st` | vascular fraction stomach |  | \- | ✓ |
| $f_{\mathrm{int\_st}}$ | `f_int_st` | interstitial fraction stomach |  | \- | ✓ |
| $f_{\mathrm{vas\_si}}$ | `f_vas_si` | vascular fraction small intestine |  | \- | ✓ |
| $f_{\mathrm{int\_si}}$ | `f_int_si` | interstitial fraction small intestine |  | \- | ✓ |
| $f_{\mathrm{vas\_la}}$ | `f_vas_la` | vascular fraction large intestine |  | \- | ✓ |
| $f_{\mathrm{int\_la}}$ | `f_int_la` | interstitial fraction large intestine |  | \- | ✓ |
| $f_{\mathrm{vas\_sp}}$ | `f_vas_sp` | vascular fraction spleen |  | \- | ✓ |
| $f_{\mathrm{int\_sp}}$ | `f_int_sp` | interstitial fraction spleen |  | \- | ✓ |
| $f_{\mathrm{vas\_pa}}$ | `f_vas_pa` | vascular fraction pancreas |  | \- | ✓ |
| $f_{\mathrm{int\_pa}}$ | `f_int_pa` | interstitial fraction pancreas |  | \- | ✓ |
| $f_{\mathrm{vas\_mu}}$ | `f_vas_mu` | vascular fraction muscle |  | \- | ✓ |
| $f_{\mathrm{int\_mu}}$ | `f_int_mu` | interstitial fraction muscle |  | \- | ✓ |
| $f_{\mathrm{vas\_sk}}$ | `f_vas_sk` | vascular fraction skin |  | \- | ✓ |
| $f_{\mathrm{int\_sk}}$ | `f_int_sk` | interstitial fraction skin |  | \- | ✓ |
| $f_{\mathrm{vas\_ad}}$ | `f_vas_ad` | vascular fraction adipose |  | \- | ✓ |
| $f_{\mathrm{int\_ad}}$ | `f_int_ad` | interstitial fraction adipose |  | \- | ✓ |
| $f_{\mathrm{vas\_bo}}$ | `f_vas_bo` | vascular fraction bone |  | \- | ✓ |
| $f_{\mathrm{int\_bo}}$ | `f_int_bo` | interstitial fraction bone |  | \- | ✓ |
| $f_{\mathrm{vas\_go}}$ | `f_vas_go` | vascular fraction gonads |  | \- | ✓ |
| $f_{\mathrm{int\_go}}$ | `f_int_go` | interstitial fraction gonads |  | \- | ✓ |
| $\mathrm{CO}_{\mathrm{base}}$ | `CO_base` | cardiac output without impairment \[l/min\] |  | l/min | ✓ |
| $\mathrm{CO}$ | `CO` | cardiac output \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qlu}$ | `Qlu` | blood flow lung \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qhe}$ | `Qhe` | blood flow heart \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qbr}$ | `Qbr` | blood flow brain \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qli}$ | `Qli` | blood flow liver \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qki}$ | `Qki` | blood flow kidney \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qst}$ | `Qst` | blood flow stomach \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qsi}$ | `Qsi` | blood flow small intestine \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qla}$ | `Qla` | blood flow large intestine \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qsp}$ | `Qsp` | blood flow spleen \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qpa}$ | `Qpa` | blood flow pancreas \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qmu}$ | `Qmu` | blood flow muscle \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qsk}$ | `Qsk` | blood flow skin \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qad}$ | `Qad` | blood flow adipose \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qbo}$ | `Qbo` | blood flow bone \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qgo}$ | `Qgo` | blood flow gonads \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qha}$ | `Qha` | hepatic arterial blood flow \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qpo}$ | `Qpo` | portal venous blood flow \[l/min\] |  | l/min | ✓ |
| $\mathrm{Qh}$ | `Qh` | liver blood flow \[l/min\] |  | l/min | ✓ |
| $\mathrm{fage}_{\mathrm{GFR}}$ | `fage_GFR` | age factor GFR | $1$ | \- | ✓ |
| $\mathrm{GFR}_{\mathrm{base}}$ | `GFR_base` | glomerular filtration rate at renal function 1 \[l/min\] |  | l/min | ✓ |
| $\mathrm{GFR}$ | `GFR` | glomerular filtration rate \[l/min\] |  | l/min | ✓ |
| $\mathrm{CP}_{\mathrm{severity}}$ | `CP_severity` | severity of liver cirrhosis | $0$ | \- | ✓ |
| $\mathrm{HF}_{\mathrm{severity}}$ | `HF_severity` | severity of heart failure | $0$ | \- | ✓ |
| $\mathrm{CA}_{\mathrm{severity}}$ | `CA_severity` | severity of cancer | $0$ | \- | ✓ |
| $\mathrm{CKD}_{\mathrm{hepatic}}$ | `CKD_hepatic` | hepatic changes of chronic kidney disease | $0$ | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{functional\_liver}}$ | `fcp_functional_liver` | cirrhosis factor functional\_liver |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{hepatic\_artery\_flow}}$ | `fcp_hepatic_artery_flow` | cirrhosis factor hepatic\_artery\_flow |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{kidney\_flow}}$ | `fcp_kidney_flow` | cirrhosis factor kidney\_flow |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{cardiac\_index}}$ | `fcp_cardiac_index` | cirrhosis factor cardiac\_index |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{gfr}}$ | `fcp_gfr` | cirrhosis factor gfr |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{albumin}}$ | `fcp_albumin` | cirrhosis factor albumin |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{agp}}$ | `fcp_agp` | cirrhosis factor agp |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{hematocrit}}$ | `fcp_hematocrit` | cirrhosis factor hematocrit |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{shunt}}$ | `fcp_shunt` | cirrhosis factor shunt |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{cyp3a4}}$ | `fcp_cyp3a4` | cirrhosis factor CYP3A4 |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{cyp3a5}}$ | `fcp_cyp3a5` | cirrhosis factor CYP3A5 |  | \- | ✓ |
| $\mathrm{fcp}_{\mathrm{rest\_flow}}$ | `fcp_rest_flow` | cirrhosis factor flow of the other organs |  | \- | ✓ |
| $\mathrm{eGFR}$ | `eGFR` | GFR per 1.73 m2 of the renal function \[l/min\] |  | l/min | ✓ |
| $\mathrm{fckd}_{\mathrm{plasma\_protein}}$ | `fckd_plasma_protein` | CKD factor plasma\_protein |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{hematocrit}}$ | `fckd_hematocrit` | CKD factor hematocrit |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{kidney\_volume}}$ | `fckd_kidney_volume` | CKD factor kidney\_volume |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{kidney\_flow}}$ | `fckd_kidney_flow` | CKD factor kidney\_flow |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{gastric\_emptying\_time}}$ | `fckd_gastric_emptying_time` | CKD factor gastric\_emptying\_time |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{si\_transit\_time}}$ | `fckd_si_transit_time` | CKD factor si\_transit\_time |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{cyp3a4}}$ | `fckd_cyp3a4` | CKD factor CYP3A4 |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{albumin}}$ | `fckd_albumin` | CKD factor albumin |  | \- | ✓ |
| $\mathrm{fckd}_{\mathrm{albumin\_binding}}$ | `fckd_albumin_binding` | CKD factor albumin\_binding |  | \- | ✓ |
| $\mathrm{fhf}_{\mathrm{liver\_flow}}$ | `fhf_liver_flow` | heart failure factor liver flow |  | \- | ✓ |
| $\mathrm{fhf}_{\mathrm{kidney\_flow}}$ | `fhf_kidney_flow` | heart failure factor kidney flow |  | \- | ✓ |
| $\mathrm{fhf}_{\mathrm{peripheral\_flow}}$ | `fhf_peripheral_flow` | heart failure factor peripheral flow |  | \- | ✓ |
| $\mathrm{fca}_{\mathrm{albumin}}$ | `fca_albumin` | cancer factor albumin |  | \- | ✓ |
| $\mathrm{fca}_{\mathrm{agp}}$ | `fca_agp` | cancer factor agp |  | \- | ✓ |
| $\mathrm{fca}_{\mathrm{hematocrit}}$ | `fca_hematocrit` | cancer factor hematocrit |  | \- | ✓ |
| $\mathrm{fca}_{\mathrm{li\_cyp3a4}}$ | `fca_li_cyp3a4` | cancer factor li\_cyp3a4 |  | \- | ✓ |
| $\mathrm{fca}_{\mathrm{si\_cyp3a4}}$ | `fca_si_cyp3a4` | cancer factor si\_cyp3a4 |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qhe}}$ | `fimp_Qhe` | impairment factor Qhe |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qbr}}$ | `fimp_Qbr` | impairment factor Qbr |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qli}}$ | `fimp_Qli` | impairment factor Qli |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qki}}$ | `fimp_Qki` | impairment factor Qki |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qst}}$ | `fimp_Qst` | impairment factor Qst |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qsi}}$ | `fimp_Qsi` | impairment factor Qsi |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qla}}$ | `fimp_Qla` | impairment factor Qla |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qsp}}$ | `fimp_Qsp` | impairment factor Qsp |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qpa}}$ | `fimp_Qpa` | impairment factor Qpa |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qmu}}$ | `fimp_Qmu` | impairment factor Qmu |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qsk}}$ | `fimp_Qsk` | impairment factor Qsk |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qad}}$ | `fimp_Qad` | impairment factor Qad |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qbo}}$ | `fimp_Qbo` | impairment factor Qbo |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Qgo}}$ | `fimp_Qgo` | impairment factor Qgo |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{CO}}$ | `fimp_CO` | impairment factor cardiac output |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{GFR}}$ | `fimp_GFR` | impairment factor GFR |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{HCT}}$ | `fimp_HCT` | impairment factor HCT |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{Mki}}$ | `fimp_Mki` | impairment factor Mki |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{albumin}}$ | `fimp_albumin` | impairment factor albumin |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{agp}}$ | `fimp_agp` | impairment factor agp |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{plasma\_protein}}$ | `fimp_plasma_protein` | impairment factor plasma\_protein |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{t\_stomach}}$ | `fimp_t_stomach` | impairment factor t\_stomach |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{t\_si}}$ | `fimp_t_si` | impairment factor t\_si |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{albumin\_ckd}}$ | `fimp_albumin_ckd` | impairment factor albumin ckd |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{li\_cyp3a4}}$ | `fimp_li_cyp3a4` | individual factor activity CYP3A4 liver |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{li\_cyp3a5}}$ | `fimp_li_cyp3a5` | individual factor activity CYP3A5 liver |  | \- | ✓ |
| $\mathrm{fimp}_{\mathrm{si\_cyp3a4}}$ | `fimp_si_cyp3a4` | individual factor activity CYP3A4 small\_intestine |  | \- | ✓ |
| $\mathrm{fabs}_{\mathrm{ref\_rap}}$ | `fabs_ref_rap` | fraction absorbed rapamycin (fasted) | $0.5$ | \- | ✓ |
| $f_{\mathrm{fabs\_fed\_rap}}$ | `f_fabs_fed_rap` | fed effect on the fraction absorbed rapamycin | $1.20035322885454$ | \- | ✓ |
| $r_{\mathrm{cyp3a5\_rap}}$ | `r_cyp3a5_rap` | capacity of CYP3A5 relative to CYP3A4 | $0.457628938029239$ | \- | ✓ |
| $g_{\mathrm{cyp3a5}}$ | `g_cyp3a5` | CYP3A5 genotype (fraction of functional alleles) | $0$ | \- | ✓ |
| $\mathrm{Mr}_{\mathrm{rap}}$ | `Mr_rap` | molecular weight rap \[g/mole\] | $914.1719$ | g/mol | ✓ |
| $\mathrm{fu}_{\mathrm{ref\_rap}}$ | `fu_ref_rap` | reference fraction unbound rap | $0.08$ | \- | ✓ |
| $\mathrm{fu}_{\mathrm{rap}}$ | `fu_rap` | fraction unbound rap |  | \- | ✓ |
| $\mathrm{Kp}_{\mathrm{rap}}$ | `Kp_rap` | tissue to plasma coefficient rap | $92.0352490134611$ | \- | ✓ |
| $\mathrm{ftissue}_{\mathrm{rap}}$ | `ftissue_rap` | whole-body exchange rap \[l/min\] | $4274.6958637086$ | l/min | ✓ |
| $\mathrm{Vti}_{\mathrm{total\_ref\_rap}}$ | `Vti_total_ref_rap` | reference tissue volume of the organs rap enters \[l\] | $62.7281724463884$ | l | ✓ |
| $\mathrm{Kbc}_{\mathrm{rap}}$ | `Kbc_rap` | blood cell to plasma coefficient rap | $328.906976744186$ | \- | ✓ |
| $\mathrm{BP}_{\mathrm{rap}}$ | `BP_rap` | blood to plasma ratio rap |  | \- | ✓ |
| $\mathrm{kslow}_{\mathrm{rap}}$ | `kslow_rap` | exchange of the slow pool rap per litre of tissue \[1/min\] | $0.000648410866448561$ | 1/min | ✓ |
| $\mathrm{Kpslow}_{\mathrm{rap}}$ | `Kpslow_rap` | slow pool to tissue coefficient rap | $3.50211544434062$ | \- | ✓ |
| $\mathrm{Mr}_{\mathrm{rap\_m}}$ | `Mr_rap_m` | molecular weight rap\_m \[g/mole\] | $914.1719$ | g/mol | ✓ |
| $\mathrm{fu}_{\mathrm{ref\_rap\_m}}$ | `fu_ref_rap_m` | reference fraction unbound rap\_m | $1$ | \- | ✓ |
| $\mathrm{fu}_{\mathrm{rap\_m}}$ | `fu_rap_m` | fraction unbound rap\_m |  | \- | ✓ |
| $f_{\mathrm{reabsorbed\_rap\_m}}$ | `f_reabsorbed_rap_m` | fraction reabsorbed rap\_m | $0.622431924828653$ | \- | ✓ |
| $\mathrm{Kp}_{\mathrm{rap\_m}}$ | `Kp_rap_m` | tissue to plasma coefficient rap\_m | $2.7$ | \- | ✓ |
| $\mathrm{Kbc}_{\mathrm{rap\_m}}$ | `Kbc_rap_m` | blood cell to plasma coefficient rap\_m | $4.95348837209302$ | \- | ✓ |
| $\mathrm{BP}_{\mathrm{rap\_m}}$ | `BP_rap_m` | blood to plasma ratio rap\_m |  | \- | ✓ |
| $k_{\mathrm{bile}}$ | `k_bile` | transit bile to intestinal lumen \[1/min\] | $0.01$ | 1/min | ✓ |
| $\mathrm{ka}_{\mathrm{rap}}$ | `ka_rap` | absorption rap \[1/hr\] | $3$ | 1/hr | ✓ |
| $\mathrm{ka}_{\mathrm{rap\_m}}$ | `ka_rap_m` | absorption rap\_m \[1/hr\] | $0$ | 1/hr | ✓ |
| $\mathrm{fabs}_{\mathrm{rap}}$ | `fabs_rap` | fraction absorbed rap |  | \- | ✓ |
| $\mathrm{FED}$ | `FED` | fed state (0 fasted, 1 fed) | $0$ | \- | ✓ |
| $\mathrm{IVDOSE}_{\mathrm{rap}}$ | `IVDOSE_rap` | intravenous dose rap \[mg\] | $0$ | mg |  |
| $\mathrm{ti}_{\mathrm{rap}}$ | `ti_rap` | injection time rap \[s\] | $10$ | s | ✓ |
| $\mathrm{Kiv}_{\mathrm{rap}}$ | `Kiv_rap` | injection rate rap \[1/min\] |  | 1/min |  |
| $\mathrm{Ri}_{\mathrm{rap}}$ | `Ri_rap` | infusion rate rap \[mg/min\] | $0$ | mg/min | ✓ |
| $\mathrm{PODOSE}_{\mathrm{rap}}$ | `PODOSE_rap` | oral dose rap (tablet) \[mg\] | $0$ | mg |  |
| $\mathrm{Ka}_{\mathrm{dis\_rap}}$ | `Ka_dis_rap` | dissolution rate rap \[1/hr\] | $3.64645771834172$ | 1/hr | ✓ |
| $f_{\mathrm{dis\_fed\_rap}}$ | `f_dis_fed_rap` | dissolution factor fed rap | $0.171348443283468$ | \- | ✓ |
| $w_{\mathrm{arm\_sk}}$ | `w_arm_sk` | weight of venous outflow of the skin in the arm vein | $0.7$ | \- | ✓ |
| $w_{\mathrm{arm\_mu}}$ | `w_arm_mu` | weight of venous outflow of the muscle in the arm vein | $0.3$ | \- | ✓ |
| $\mathrm{Car}_{\mathrm{free\_rap}}$ | `Car_free_rap` | unbound plasma concentration rap arterial \[mM\] |  | mmol/l |  |
| $\mathrm{Car}_{\mathrm{blood\_rap}}$ | `Car_blood_rap` | blood concentration rap arterial \[mM\] |  | mmol/l |  |
| $\mathrm{Cve}_{\mathrm{free\_rap}}$ | `Cve_free_rap` | unbound plasma concentration rap venous \[mM\] |  | mmol/l |  |
| $\mathrm{Cve}_{\mathrm{blood\_rap}}$ | `Cve_blood_rap` | blood concentration rap venous \[mM\] |  | mmol/l |  |
| $\mathrm{Cpo}_{\mathrm{free\_rap}}$ | `Cpo_free_rap` | unbound plasma concentration rap portal \[mM\] |  | mmol/l |  |
| $\mathrm{Cpo}_{\mathrm{blood\_rap}}$ | `Cpo_blood_rap` | blood concentration rap portal \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{rap}}$ | `Chv_rap` | hepatic vein plasma concentration rap \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{free\_rap}}$ | `Chv_free_rap` | hepatic vein unbound plasma concentration rap \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{blood\_rap}}$ | `Chv_blood_rap` | hepatic vein blood concentration rap \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{rap}}$ | `Carm_rap` | arm vein plasma concentration rap \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{free\_rap}}$ | `Carm_free_rap` | arm vein unbound plasma concentration rap \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{blood\_rap}}$ | `Carm_blood_rap` | arm vein blood concentration rap \[mM\] |  | mmol/l |  |
| $\mathrm{Car}_{\mathrm{free\_rap\_m}}$ | `Car_free_rap_m` | unbound plasma concentration rap\_m arterial \[mM\] |  | mmol/l |  |
| $\mathrm{Car}_{\mathrm{blood\_rap\_m}}$ | `Car_blood_rap_m` | blood concentration rap\_m arterial \[mM\] |  | mmol/l |  |
| $\mathrm{Cve}_{\mathrm{free\_rap\_m}}$ | `Cve_free_rap_m` | unbound plasma concentration rap\_m venous \[mM\] |  | mmol/l |  |
| $\mathrm{Cve}_{\mathrm{blood\_rap\_m}}$ | `Cve_blood_rap_m` | blood concentration rap\_m venous \[mM\] |  | mmol/l |  |
| $\mathrm{Cpo}_{\mathrm{free\_rap\_m}}$ | `Cpo_free_rap_m` | unbound plasma concentration rap\_m portal \[mM\] |  | mmol/l |  |
| $\mathrm{Cpo}_{\mathrm{blood\_rap\_m}}$ | `Cpo_blood_rap_m` | blood concentration rap\_m portal \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{rap\_m}}$ | `Chv_rap_m` | hepatic vein plasma concentration rap\_m \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{free\_rap\_m}}$ | `Chv_free_rap_m` | hepatic vein unbound plasma concentration rap\_m \[mM\] |  | mmol/l |  |
| $\mathrm{Chv}_{\mathrm{blood\_rap\_m}}$ | `Chv_blood_rap_m` | hepatic vein blood concentration rap\_m \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{rap\_m}}$ | `Carm_rap_m` | arm vein plasma concentration rap\_m \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{free\_rap\_m}}$ | `Carm_free_rap_m` | arm vein unbound plasma concentration rap\_m \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{blood\_rap\_m}}$ | `Carm_blood_rap_m` | arm vein blood concentration rap\_m \[mM\] |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{blood\_raptot}}$ | `Carm_blood_raptot` | rapamycin and metabolites (arm vein blood) |  | mmol/l |  |
| $\mathrm{Carm}_{\mathrm{raptot}}$ | `Carm_raptot` | rapamycin and metabolites (arm vein plasma) |  | mmol/l |  |
| $\mathrm{Afeces}_{\mathrm{raptot}}$ | `Afeces_raptot` | rapamycin and metabolites (feces) |  | mmol |  |
| $\mathrm{Cout}_{\mathrm{lu\_rap}}$ | `Cout_lu_rap` | outflow plasma concentration rap lung \[mM\] |  | mmol/l |  |
| $\mathrm{LU}_{\mathrm{\_PS\_rap}}$ | `LU__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{LU}_{\mathrm{\_Cu\_ti\_rap}}$ | `LU__Cu_ti_rap` | unbound concentration rap tissue lung \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{lu\_rap\_m}}$ | `Cout_lu_rap_m` | outflow plasma concentration rap\_m lung \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{he\_rap}}$ | `Cout_he_rap` | outflow plasma concentration rap heart \[mM\] |  | mmol/l |  |
| $\mathrm{HE}_{\mathrm{\_PS\_rap}}$ | `HE__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{HE}_{\mathrm{\_Cu\_ti\_rap}}$ | `HE__Cu_ti_rap` | unbound concentration rap tissue heart \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{he\_rap\_m}}$ | `Cout_he_rap_m` | outflow plasma concentration rap\_m heart \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{br\_rap}}$ | `Cout_br_rap` | outflow plasma concentration rap brain \[mM\] |  | mmol/l |  |
| $\mathrm{BR}_{\mathrm{\_PS\_rap}}$ | `BR__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{BR}_{\mathrm{\_Cu\_ti\_rap}}$ | `BR__Cu_ti_rap` | unbound concentration rap tissue brain \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{br\_rap\_m}}$ | `Cout_br_rap_m` | outflow plasma concentration rap\_m brain \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{li\_rap}}$ | `Cout_li_rap` | outflow plasma concentration rap liver \[mM\] |  | mmol/l |  |
| $\mathrm{LI}_{\mathrm{\_kps\_rap}}$ | `LI__kps_rap` | exchange per volume plasma and tissue rap \[1/min\] | $117584.227467811$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_PS\_rap}}$ | `LI__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_Cu\_ti\_rap}}$ | `LI__Cu_ti_rap` | unbound concentration rap tissue liver \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{li\_rap\_m}}$ | `Cout_li_rap_m` | outflow plasma concentration rap\_m liver \[mM\] |  | mmol/l |  |
| $\mathrm{LI}_{\mathrm{\_f\_water\_int}}$ | `LI__f_water_int` | water fraction interstitial fluid | $0.93049$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_f\_water\_pls}}$ | `LI__f_water_pls` | water fraction plasma | $0.93049$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_r\_protein\_int\_pls}}$ | `LI__r_protein_int_pls` | protein of the interstitial fluid relative to plasma | $0.37$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_K\_int\_pls\_rap\_m}}$ | `LI__K_int_pls_rap_m` | interstitial to plasma coefficient rap\_m |  | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_rap\_m}}$ | `LI__K_cell_pls_rap_m` | intracellular to plasma coefficient rap\_m |  | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_k\_vas}}$ | `LI__k_vas` | exchange plasma and interstitium per organ volume \[1/min\] | $1000$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_PS\_vas}}$ | `LI__PS_vas` | exchange plasma and interstitium \[l/min\] |  | l/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_kps\_rap\_m}}$ | `LI__kps_rap_m` | exchange per volume plasma and tissue rap\_m \[1/min\] | $178.860515021459$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_PS\_rap\_m}}$ | `LI__PS_rap_m` | exchange plasma and tissue rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_Cu\_is\_rap\_m}}$ | `LI__Cu_is_rap_m` | unbound concentration rap\_m interstitium liver \[mM\] |  | mmol/l |  |
| $\mathrm{LI}_{\mathrm{\_Cu\_ic\_rap\_m}}$ | `LI__Cu_ic_rap_m` | unbound concentration rap\_m intracellular space liver \[mM\] |  | mmol/l |  |
| $\mathrm{LI}_{\mathrm{\_f\_cyp3a4}}$ | `LI__f_cyp3a4` | activity CYP3A4 | $1$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_f\_cyp3a5}}$ | `LI__f_cyp3a5` | activity CYP3A5 | $1$ | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_RAP2RX\_k}}$ | `LI__RAP2RX_k` | clearance per volume RAP2RX \[1/min\] | $30.7488687686119$ | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_RAP2RX5\_k}}$ | `LI__RAP2RX5_k` | clearance per volume RAP2RX5 \[1/min\] |  | 1/min | ✓ |
| $\mathrm{LI}_{\mathrm{\_RAP2RX5\_k\_ratio}}$ | `LI__RAP2RX5_k_ratio` | ratio RAP2RX5\_k to RAP2RX\_k |  | \- | ✓ |
| $\mathrm{LI}_{\mathrm{\_RXBEX\_k}}$ | `LI__RXBEX_k` | clearance per volume RXBEX \[1/min\] | $0.0993669527896996$ | 1/min | ✓ |
| $\mathrm{Cout}_{\mathrm{ki\_rap}}$ | `Cout_ki_rap` | outflow plasma concentration rap kidney \[mM\] |  | mmol/l |  |
| $\mathrm{KI}_{\mathrm{\_PS\_rap}}$ | `KI__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{KI}_{\mathrm{\_Cu\_ti\_rap}}$ | `KI__Cu_ti_rap` | unbound concentration rap tissue kidney \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{ki\_rap\_m}}$ | `Cout_ki_rap_m` | outflow plasma concentration rap\_m kidney \[mM\] |  | mmol/l |  |
| $\mathrm{Rurine}_{\mathrm{rap\_m}}$ | `Rurine_rap_m` | urinary excretion rate rap\_m \[mmole/min\] |  | mmol/min |  |
| $\mathrm{Cout}_{\mathrm{st\_rap}}$ | `Cout_st_rap` | outflow plasma concentration rap stomach \[mM\] |  | mmol/l |  |
| $\mathrm{ST}_{\mathrm{\_PS\_rap}}$ | `ST__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{ST}_{\mathrm{\_Cu\_ti\_rap}}$ | `ST__Cu_ti_rap` | unbound concentration rap tissue stomach \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{st\_rap\_m}}$ | `Cout_st_rap_m` | outflow plasma concentration rap\_m stomach \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_Vgu}}$ | `GU__Vgu` | volume intestine \[l\] |  | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_vas\_gu}}$ | `GU__f_vas_gu` | vascular fraction intestine |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_wall}}$ | `GU__f_wall` | fraction of the intestinal tissue without the mucosa |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_st}}$ | `GU__T_st` | transit time stomach \[min\] | $22.79$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_du}}$ | `GU__T_du` | transit time duodenum \[min\] | $14.3$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_du}}$ | `GU__f_area_du` | absorption area factor duodenum | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_jej1}}$ | `GU__T_jej1` | transit time upper jejunum \[min\] | $35.74$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_jej1}}$ | `GU__f_area_jej1` | absorption area factor upper jejunum | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_jej2}}$ | `GU__T_jej2` | transit time lower jejunum \[min\] | $35.74$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_jej2}}$ | `GU__f_area_jej2` | absorption area factor lower jejunum | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_ile1}}$ | `GU__T_ile1` | transit time upper ileum \[min\] | $53.11$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_ile1}}$ | `GU__f_area_ile1` | absorption area factor upper ileum | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_ile2}}$ | `GU__T_ile2` | transit time lower ileum \[min\] | $53.11$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_ile2}}$ | `GU__f_area_ile2` | absorption area factor lower ileum | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_cae}}$ | `GU__T_cae` | transit time caecum \[min\] | $339$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_cae}}$ | `GU__f_area_cae` | absorption area factor caecum | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_asc}}$ | `GU__T_asc` | transit time colon ascendens \[min\] | $339$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_asc}}$ | `GU__f_area_asc` | absorption area factor colon ascendens | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_tra}}$ | `GU__T_tra` | transit time colon transversum \[min\] | $342$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_tra}}$ | `GU__f_area_tra` | absorption area factor colon transversum | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_des}}$ | `GU__T_des` | transit time colon descendens \[min\] | $342$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_des}}$ | `GU__f_area_des` | absorption area factor colon descendens | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_sig}}$ | `GU__T_sig` | transit time colon sigmoid \[min\] | $372$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_sig}}$ | `GU__f_area_sig` | absorption area factor colon sigmoid | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_rec}}$ | `GU__T_rec` | transit time rectum \[min\] | $372$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_area\_rec}}$ | `GU__f_area_rec` | absorption area factor rectum | $0.0362$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_T\_st\_fed}}$ | `GU__T_st_fed` | transit time stomach fed \[min\] | $63.48$ | min | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}}$ | `GU__f_mucosa_volume` | mucosa fraction of the intestinal tissue | $0.1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}}$ | `GU__f_mucosa_flow` | mucosa fraction of the intestinal blood flow | $0.7$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_du}}$ | `GU__Qmu_du` | blood flow mucosa duodenum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_jej1}}$ | `GU__Qmu_jej1` | blood flow mucosa upper jejunum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_jej2}}$ | `GU__Qmu_jej2` | blood flow mucosa lower jejunum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_ile1}}$ | `GU__Qmu_ile1` | blood flow mucosa upper ileum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_ile2}}$ | `GU__Qmu_ile2` | blood flow mucosa lower ileum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_cae}}$ | `GU__Qmu_cae` | blood flow mucosa caecum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_asc}}$ | `GU__Qmu_asc` | blood flow mucosa colon ascendens \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_tra}}$ | `GU__Qmu_tra` | blood flow mucosa colon transversum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_des}}$ | `GU__Qmu_des` | blood flow mucosa colon descendens \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_sig}}$ | `GU__Qmu_sig` | blood flow mucosa colon sigmoid \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_rec}}$ | `GU__Qmu_rec` | blood flow mucosa rectum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_total}}$ | `GU__Vmu_total` | volume mucosa \[l\] |  | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qmu\_total}}$ | `GU__Qmu_total` | blood flow mucosa \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgu}}$ | `GU__Qgu` | blood flow intestine \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgu\_wall}}$ | `GU__Qgu_wall` | blood flow intestinal wall \[l/min\] |  | l/min | ✓ |
| $\mathrm{Cout}_{\mathrm{si\_rap}}$ | `Cout_si_rap` | outflow plasma concentration rap small intestine \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_rap}}$ | `GU__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_ti\_rap}}$ | `GU__Cu_ti_rap` | unbound concentration rap tissue small intestine \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}$ | `GU__K_mu_rap` | mucosa to plasma coefficient rap |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}}$ | `GU__PS_mu_ref_rap` | exchange mucosal blood and mucosa rap \[l/min\] | $2.27466538071549$ | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Vmu\_si}}$ | `GU__Vmu_si` | volume mucosa small intestine \[l\] |  | l | ✓ |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_du\_rap}}$ | `GU__PS_mu_du_rap` | exchange mucosal blood and mucosa duodenum rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_du\_rap}}$ | `GU__Qgut_du_rap` | hybrid flow rap mucosa duodenum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_du\_rap}}$ | `GU__Cu_mu_du_rap` | unbound concentration rap mucosa duodenum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_jej1\_rap}}$ | `GU__PS_mu_jej1_rap` | exchange mucosal blood and mucosa upper jejunum rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_jej1\_rap}}$ | `GU__Qgut_jej1_rap` | hybrid flow rap mucosa upper jejunum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_jej1\_rap}}$ | `GU__Cu_mu_jej1_rap` | unbound concentration rap mucosa upper jejunum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_jej2\_rap}}$ | `GU__PS_mu_jej2_rap` | exchange mucosal blood and mucosa lower jejunum rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_jej2\_rap}}$ | `GU__Qgut_jej2_rap` | hybrid flow rap mucosa lower jejunum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_jej2\_rap}}$ | `GU__Cu_mu_jej2_rap` | unbound concentration rap mucosa lower jejunum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_ile1\_rap}}$ | `GU__PS_mu_ile1_rap` | exchange mucosal blood and mucosa upper ileum rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_ile1\_rap}}$ | `GU__Qgut_ile1_rap` | hybrid flow rap mucosa upper ileum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_ile1\_rap}}$ | `GU__Cu_mu_ile1_rap` | unbound concentration rap mucosa upper ileum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_ile2\_rap}}$ | `GU__PS_mu_ile2_rap` | exchange mucosal blood and mucosa lower ileum rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_ile2\_rap}}$ | `GU__Qgut_ile2_rap` | hybrid flow rap mucosa lower ileum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_ile2\_rap}}$ | `GU__Cu_mu_ile2_rap` | unbound concentration rap mucosa lower ileum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_cae\_rap}}$ | `GU__PS_mu_cae_rap` | exchange mucosal blood and mucosa caecum rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_cae\_rap}}$ | `GU__Qgut_cae_rap` | hybrid flow rap mucosa caecum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_cae\_rap}}$ | `GU__Cu_mu_cae_rap` | unbound concentration rap mucosa caecum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_asc\_rap}}$ | `GU__PS_mu_asc_rap` | exchange mucosal blood and mucosa colon ascendens rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_asc\_rap}}$ | `GU__Qgut_asc_rap` | hybrid flow rap mucosa colon ascendens \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_asc\_rap}}$ | `GU__Cu_mu_asc_rap` | unbound concentration rap mucosa colon ascendens \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_tra\_rap}}$ | `GU__PS_mu_tra_rap` | exchange mucosal blood and mucosa colon transversum rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_tra\_rap}}$ | `GU__Qgut_tra_rap` | hybrid flow rap mucosa colon transversum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_tra\_rap}}$ | `GU__Cu_mu_tra_rap` | unbound concentration rap mucosa colon transversum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_des\_rap}}$ | `GU__PS_mu_des_rap` | exchange mucosal blood and mucosa colon descendens rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_des\_rap}}$ | `GU__Qgut_des_rap` | hybrid flow rap mucosa colon descendens \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_des\_rap}}$ | `GU__Cu_mu_des_rap` | unbound concentration rap mucosa colon descendens \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_sig\_rap}}$ | `GU__PS_mu_sig_rap` | exchange mucosal blood and mucosa colon sigmoid rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_sig\_rap}}$ | `GU__Qgut_sig_rap` | hybrid flow rap mucosa colon sigmoid \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_sig\_rap}}$ | `GU__Cu_mu_sig_rap` | unbound concentration rap mucosa colon sigmoid \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_rec\_rap}}$ | `GU__PS_mu_rec_rap` | exchange mucosal blood and mucosa rectum rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_rec\_rap}}$ | `GU__Qgut_rec_rap` | hybrid flow rap mucosa rectum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_rec\_rap}}$ | `GU__Cu_mu_rec_rap` | unbound concentration rap mucosa rectum \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{si\_rap\_m}}$ | `Cout_si_rap_m` | outflow plasma concentration rap\_m small intestine \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}$ | `GU__K_mu_rap_m` | mucosa to plasma coefficient rap\_m |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}}$ | `GU__PS_mu_ref_rap_m` | exchange mucosal blood and mucosa rap\_m \[l/min\] | $0.04944987386989$ | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_du\_rap\_m}}$ | `GU__PS_mu_du_rap_m` | exchange mucosal blood and mucosa duodenum rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_du\_rap\_m}}$ | `GU__Qgut_du_rap_m` | hybrid flow rap\_m mucosa duodenum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_du\_rap\_m}}$ | `GU__Cu_mu_du_rap_m` | unbound concentration rap\_m mucosa duodenum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_jej1\_rap\_m}}$ | `GU__PS_mu_jej1_rap_m` | exchange mucosal blood and mucosa upper jejunum rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_jej1\_rap\_m}}$ | `GU__Qgut_jej1_rap_m` | hybrid flow rap\_m mucosa upper jejunum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_jej1\_rap\_m}}$ | `GU__Cu_mu_jej1_rap_m` | unbound concentration rap\_m mucosa upper jejunum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_jej2\_rap\_m}}$ | `GU__PS_mu_jej2_rap_m` | exchange mucosal blood and mucosa lower jejunum rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_jej2\_rap\_m}}$ | `GU__Qgut_jej2_rap_m` | hybrid flow rap\_m mucosa lower jejunum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_jej2\_rap\_m}}$ | `GU__Cu_mu_jej2_rap_m` | unbound concentration rap\_m mucosa lower jejunum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_ile1\_rap\_m}}$ | `GU__PS_mu_ile1_rap_m` | exchange mucosal blood and mucosa upper ileum rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_ile1\_rap\_m}}$ | `GU__Qgut_ile1_rap_m` | hybrid flow rap\_m mucosa upper ileum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_ile1\_rap\_m}}$ | `GU__Cu_mu_ile1_rap_m` | unbound concentration rap\_m mucosa upper ileum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_ile2\_rap\_m}}$ | `GU__PS_mu_ile2_rap_m` | exchange mucosal blood and mucosa lower ileum rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_ile2\_rap\_m}}$ | `GU__Qgut_ile2_rap_m` | hybrid flow rap\_m mucosa lower ileum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_ile2\_rap\_m}}$ | `GU__Cu_mu_ile2_rap_m` | unbound concentration rap\_m mucosa lower ileum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_cae\_rap\_m}}$ | `GU__PS_mu_cae_rap_m` | exchange mucosal blood and mucosa caecum rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_cae\_rap\_m}}$ | `GU__Qgut_cae_rap_m` | hybrid flow rap\_m mucosa caecum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_cae\_rap\_m}}$ | `GU__Cu_mu_cae_rap_m` | unbound concentration rap\_m mucosa caecum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_asc\_rap\_m}}$ | `GU__PS_mu_asc_rap_m` | exchange mucosal blood and mucosa colon ascendens rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_asc\_rap\_m}}$ | `GU__Qgut_asc_rap_m` | hybrid flow rap\_m mucosa colon ascendens \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_asc\_rap\_m}}$ | `GU__Cu_mu_asc_rap_m` | unbound concentration rap\_m mucosa colon ascendens \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_tra\_rap\_m}}$ | `GU__PS_mu_tra_rap_m` | exchange mucosal blood and mucosa colon transversum rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_tra\_rap\_m}}$ | `GU__Qgut_tra_rap_m` | hybrid flow rap\_m mucosa colon transversum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_tra\_rap\_m}}$ | `GU__Cu_mu_tra_rap_m` | unbound concentration rap\_m mucosa colon transversum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_des\_rap\_m}}$ | `GU__PS_mu_des_rap_m` | exchange mucosal blood and mucosa colon descendens rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_des\_rap\_m}}$ | `GU__Qgut_des_rap_m` | hybrid flow rap\_m mucosa colon descendens \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_des\_rap\_m}}$ | `GU__Cu_mu_des_rap_m` | unbound concentration rap\_m mucosa colon descendens \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_sig\_rap\_m}}$ | `GU__PS_mu_sig_rap_m` | exchange mucosal blood and mucosa colon sigmoid rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_sig\_rap\_m}}$ | `GU__Qgut_sig_rap_m` | hybrid flow rap\_m mucosa colon sigmoid \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_sig\_rap\_m}}$ | `GU__Cu_mu_sig_rap_m` | unbound concentration rap\_m mucosa colon sigmoid \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_PS\_mu\_rec\_rap\_m}}$ | `GU__PS_mu_rec_rap_m` | exchange mucosal blood and mucosa rectum rap\_m \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Qgut\_rec\_rap\_m}}$ | `GU__Qgut_rec_rap_m` | hybrid flow rap\_m mucosa rectum \[l/min\] |  | l/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_Cu\_mu\_rec\_rap\_m}}$ | `GU__Cu_mu_rec_rap_m` | unbound concentration rap\_m mucosa rectum \[mM\] |  | mmol/l |  |
| $\mathrm{GU}_{\mathrm{\_f\_cyp3a4}}$ | `GU__f_cyp3a4` | activity CYP3A4 | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_w\_cyp3a4\_du}}$ | `GU__w_cyp3a4_du` | share cyp3a4 mucosa duodenum |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_RAP2RXGU\_k}}$ | `GU__RAP2RXGU_k` | clearance per volume RAP2RXGU \[1/min\] | $4.64746951752255$ | 1/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_w\_cyp3a4\_jej1}}$ | `GU__w_cyp3a4_jej1` | share cyp3a4 mucosa upper jejunum |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_w\_cyp3a4\_jej2}}$ | `GU__w_cyp3a4_jej2` | share cyp3a4 mucosa lower jejunum |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_w\_cyp3a4\_ile1}}$ | `GU__w_cyp3a4_ile1` | share cyp3a4 mucosa upper ileum |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_w\_cyp3a4\_ile2}}$ | `GU__w_cyp3a4_ile2` | share cyp3a4 mucosa lower ileum |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_cyp3a5}}$ | `GU__f_cyp3a5` | activity CYP3A5 | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_w\_uniform\_du}}$ | `GU__w_uniform_du` | share uniform mucosa duodenum |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_RAP2RX5GU\_k}}$ | `GU__RAP2RX5GU_k` | clearance per volume RAP2RX5GU \[1/min\] |  | 1/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_RAP2RX5GU\_k\_ratio}}$ | `GU__RAP2RX5GU_k_ratio` | ratio RAP2RX5GU\_k to RAP2RXGU\_k |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_w\_uniform\_jej1}}$ | `GU__w_uniform_jej1` | share uniform mucosa upper jejunum |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_w\_uniform\_jej2}}$ | `GU__w_uniform_jej2` | share uniform mucosa lower jejunum |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_w\_uniform\_ile1}}$ | `GU__w_uniform_ile1` | share uniform mucosa upper ileum |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_w\_uniform\_ile2}}$ | `GU__w_uniform_ile2` | share uniform mucosa lower ileum |  | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_f\_abcb1}}$ | `GU__f_abcb1` | activity ABCB1 | $1$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_RAPPG\_k}}$ | `GU__RAPPG_k` | clearance per volume RAPPG \[1/min\] |  | 1/min | ✓ |
| $\mathrm{GU}_{\mathrm{\_RAPPG\_k\_ratio}}$ | `GU__RAPPG_k_ratio` | ratio RAPPG\_k to RAP2RXGU\_k | $0.2$ | \- | ✓ |
| $\mathrm{GU}_{\mathrm{\_RXEFF\_k}}$ | `GU__RXEFF_k` | clearance per volume RXEFF \[1/min\] | $100$ | 1/min | ✓ |
| $T_{\mathrm{st\_eff}}$ | `T_st_eff` | transit time stomach \[min\] |  | min | ✓ |
| $\mathrm{Cout}_{\mathrm{sp\_rap}}$ | `Cout_sp_rap` | outflow plasma concentration rap spleen \[mM\] |  | mmol/l |  |
| $\mathrm{SP}_{\mathrm{\_PS\_rap}}$ | `SP__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{SP}_{\mathrm{\_Cu\_ti\_rap}}$ | `SP__Cu_ti_rap` | unbound concentration rap tissue spleen \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{sp\_rap\_m}}$ | `Cout_sp_rap_m` | outflow plasma concentration rap\_m spleen \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{pa\_rap}}$ | `Cout_pa_rap` | outflow plasma concentration rap pancreas \[mM\] |  | mmol/l |  |
| $\mathrm{PA}_{\mathrm{\_PS\_rap}}$ | `PA__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{PA}_{\mathrm{\_Cu\_ti\_rap}}$ | `PA__Cu_ti_rap` | unbound concentration rap tissue pancreas \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{pa\_rap\_m}}$ | `Cout_pa_rap_m` | outflow plasma concentration rap\_m pancreas \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{mu\_rap}}$ | `Cout_mu_rap` | outflow plasma concentration rap muscle \[mM\] |  | mmol/l |  |
| $\mathrm{MU}_{\mathrm{\_PS\_rap}}$ | `MU__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{MU}_{\mathrm{\_Cu\_ti\_rap}}$ | `MU__Cu_ti_rap` | unbound concentration rap tissue muscle \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{mu\_rap\_m}}$ | `Cout_mu_rap_m` | outflow plasma concentration rap\_m muscle \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{sk\_rap}}$ | `Cout_sk_rap` | outflow plasma concentration rap skin \[mM\] |  | mmol/l |  |
| $\mathrm{SK}_{\mathrm{\_PS\_rap}}$ | `SK__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{SK}_{\mathrm{\_Cu\_ti\_rap}}$ | `SK__Cu_ti_rap` | unbound concentration rap tissue skin \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{sk\_rap\_m}}$ | `Cout_sk_rap_m` | outflow plasma concentration rap\_m skin \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{ad\_rap}}$ | `Cout_ad_rap` | outflow plasma concentration rap adipose \[mM\] |  | mmol/l |  |
| $\mathrm{AD}_{\mathrm{\_PS\_rap}}$ | `AD__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{AD}_{\mathrm{\_Cu\_ti\_rap}}$ | `AD__Cu_ti_rap` | unbound concentration rap tissue adipose \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{ad\_rap\_m}}$ | `Cout_ad_rap_m` | outflow plasma concentration rap\_m adipose \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{bo\_rap}}$ | `Cout_bo_rap` | outflow plasma concentration rap bone \[mM\] |  | mmol/l |  |
| $\mathrm{BO}_{\mathrm{\_PS\_rap}}$ | `BO__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{BO}_{\mathrm{\_Cu\_ti\_rap}}$ | `BO__Cu_ti_rap` | unbound concentration rap tissue bone \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{bo\_rap\_m}}$ | `Cout_bo_rap_m` | outflow plasma concentration rap\_m bone \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{go\_rap}}$ | `Cout_go_rap` | outflow plasma concentration rap gonads \[mM\] |  | mmol/l |  |
| $\mathrm{GO}_{\mathrm{\_PS\_rap}}$ | `GO__PS_rap` | exchange plasma and tissue rap \[l/min\] |  | l/min | ✓ |
| $\mathrm{GO}_{\mathrm{\_Cu\_ti\_rap}}$ | `GO__Cu_ti_rap` | unbound concentration rap tissue gonads \[mM\] |  | mmol/l |  |
| $\mathrm{Cout}_{\mathrm{go\_rap\_m}}$ | `Cout_go_rap_m` | outflow plasma concentration rap\_m gonads \[mM\] |  | mmol/l |  |

## Initial values and assignment rules

The model starts with these values at $t = 0$.

$$
\begin{aligned}
\mathrm{Car}_{\mathrm{rap}} &= 0 \\[1ex]
\mathrm{Car}_{\mathrm{rap\_m}} &= 0 \\[1ex]
\mathrm{Cve}_{\mathrm{rap}} &= 0 \\[1ex]
\mathrm{Cve}_{\mathrm{rap\_m}} &= 0 \\[1ex]
\mathrm{Cpo}_{\mathrm{rap}} &= 0 \\[1ex]
\mathrm{Cpo}_{\mathrm{rap\_m}} &= 0 \\[1ex]
\mathrm{Afeces}_{\mathrm{rap}} &= 0 \\[1ex]
\mathrm{Cbile}_{\mathrm{rap}} &= 0 \\[1ex]
\mathrm{Aurine}_{\mathrm{rap\_m}} &= 0 \\[1ex]
\mathrm{Afeces}_{\mathrm{rap\_m}} &= 0 \\[1ex]
\mathrm{Cbile}_{\mathrm{rap\_m}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{HE}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{HE}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{HE}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{HE}_{\mathrm{\_Cslow\_rap}} &= 0 \\[1ex]
\mathrm{BR}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{BR}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{BR}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{BR}_{\mathrm{\_Cslow\_rap}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cis\_rap\_m}} &= 0 \\[1ex]
\mathrm{LI}_{\mathrm{\_Cic\_rap\_m}} &= 0 \\[1ex]
\mathrm{KI}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{KI}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{KI}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{ST}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{ST}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{ST}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_des\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_st\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_des\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_du\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_cae\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_asc\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_tra\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_des\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_sig\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Asolid\_rec\_rap}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_des\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_st\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_du\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_des\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap\_m}} &= 0 \\[1ex]
\mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap\_m}} &= 0 \\[1ex]
\mathrm{SP}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{SP}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{SP}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{PA}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{PA}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{PA}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{MU}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{MU}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{MU}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{MU}_{\mathrm{\_Cslow\_rap}} &= 0 \\[1ex]
\mathrm{SK}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{SK}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{SK}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{SK}_{\mathrm{\_Cslow\_rap}} &= 0 \\[1ex]
\mathrm{AD}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{AD}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{AD}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{AD}_{\mathrm{\_Cslow\_rap}} &= 0 \\[1ex]
\mathrm{BO}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{BO}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{BO}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{BO}_{\mathrm{\_Cslow\_rap}} &= 0 \\[1ex]
\mathrm{GO}_{\mathrm{\_Cpl\_rap}} &= 0 \\[1ex]
\mathrm{GO}_{\mathrm{\_Cti\_rap}} &= 0 \\[1ex]
\mathrm{GO}_{\mathrm{\_Cpl\_rap\_m}} &= 0 \\[1ex]
\mathrm{GO}_{\mathrm{\_Cslow\_rap}} &= 0 \\[1ex]
\mathrm{BSA}_{\mathrm{ref}} &= 0.007184 \cdot \mathopen{}\left(\frac{\mathrm{BW}_{\mathrm{ref}}}{1}\right)^{0.425} \cdot \mathopen{}\left(\frac{\mathrm{HEIGHT}_{\mathrm{ref}}}{1}\right)^{0.725} \\[1ex]
\mathrm{FFM}_{\mathrm{ref}} &= \frac{\mathrm{BW}_{\mathrm{ref}} \cdot 9270}{6680 + \frac{216 \cdot \frac{\mathrm{BW}_{\mathrm{ref}}}{1}}{\mathopen{}\left(\frac{\mathrm{HEIGHT}_{\mathrm{ref}}}{100}\right)^{2}}} \cdot \mathrm{fage}_{\mathrm{FFM}} \\[1ex]
\mathrm{HCT}_{\mathrm{ref}} &= 0.43 \cdot \mathrm{fage}_{\mathrm{HCT}} \\[1ex]
\mathrm{fage}_{\mathrm{Qrest}} &= \frac{1 - 0.129659643435981 \cdot \mathrm{fage}_{\mathrm{Qbr}}}{0.870340356564019} \\[1ex]
\mathrm{fage}_{\mathrm{Qother}} &= \frac{1 - 0.129659643435981 - 0.0702323068611561 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.0432198811453268 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.0108049702863317 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.108049702863317 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.0324149108589951 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.0108049702863317 \cdot \mathrm{fage}_{\mathrm{Qli}} - 0.205294435440303 \cdot \mathrm{fage}_{\mathrm{Qki}}}{0.389519178822258} \\[1ex]
\mathrm{fQhe} &= 0.0432198811453268 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{fQbr} &= 0.129659643435981 \cdot \mathrm{fage}_{\mathrm{Qbr}} \\[1ex]
\mathrm{fQli} &= 0.0702323068611561 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQki} &= 0.205294435440303 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qki}} \\[1ex]
\mathrm{fQst} &= 0.0108049702863317 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQsi} &= 0.108049702863317 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQla} &= 0.0432198811453268 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQsp} &= 0.0324149108589951 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQpa} &= 0.0108049702863317 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qli}} \\[1ex]
\mathrm{fQmu} &= 0.183684494867639 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{fQsk} &= 0.0540248514316586 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{fQad} &= 0.0540248514316586 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{fQbo} &= 0.0540248514316586 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{fQgo} &= 0.000540248514316586 \cdot \mathrm{fage}_{\mathrm{Qrest}} \cdot \mathrm{fage}_{\mathrm{Qother}} \\[1ex]
\mathrm{BMI} &= \frac{\frac{\mathrm{BW}}{1}}{\mathopen{}\left(\frac{\mathrm{HEIGHT}}{100}\right)^{2}} \cdot 1 \\[1ex]
\mathrm{BSA} &= 0.007184 \cdot \mathopen{}\left(\frac{\mathrm{BW}}{1}\right)^{0.425} \cdot \mathopen{}\left(\frac{\mathrm{HEIGHT}}{1}\right)^{0.725} \\[1ex]
\mathrm{FFM} &= \frac{\mathrm{BW} \cdot 9270}{6680 + \frac{216 \cdot \mathrm{BMI}}{1}} \cdot \mathrm{fage}_{\mathrm{FFM}} \\[1ex]
\mathrm{Mbr} &= \mathrm{Mbr}_{\mathrm{ref}} \\[1ex]
\mathrm{Msk} &= \frac{\mathrm{Msk}_{\mathrm{ref}} \cdot \mathrm{BSA}}{\mathrm{BSA}_{\mathrm{ref}}} \\[1ex]
\mathrm{SV}_{\mathrm{tis}} &= \frac{\mathrm{FFM} - \mathrm{Mbr} - \mathrm{Msk}}{\mathrm{FFM}_{\mathrm{ref}} - \mathrm{Mbr}_{\mathrm{ref}} - \mathrm{Msk}_{\mathrm{ref}}} \\[1ex]
\mathrm{Vblood} &= \mathrm{Vblood}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mlu} &= \mathrm{Mlu}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mhe} &= \mathrm{Mhe}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mli} &= \mathrm{Mli}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mst} &= \mathrm{Mst}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Msi} &= \mathrm{Msi}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mla} &= \mathrm{Mla}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Msp} &= \mathrm{Msp}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mpa} &= \mathrm{Mpa}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mmu} &= \mathrm{Mmu}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mbo} &= \mathrm{Mbo}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Mgo} &= \mathrm{Mgo}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \\[1ex]
\mathrm{Vlu} &= \frac{\mathrm{Mlu}}{1} + 0.125 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vhe} &= \frac{\mathrm{Mhe}}{1} + 0.01 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vbr} &= \frac{\mathrm{Mbr}}{1.04} + 0.012 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vli} &= \frac{\mathrm{Mli}}{1} + 0.1 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vst} &= \frac{\mathrm{Mst}}{1.045} + 0.01 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vsi} &= \frac{\mathrm{Msi}}{1.045} + 0.038 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vla} &= \frac{\mathrm{Mla}}{1.045} + 0.022 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vsp} &= \frac{\mathrm{Msp}}{1.06} + 0.014 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vpa} &= \frac{\mathrm{Mpa}}{1} + 0.006 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vmu} &= \frac{\mathrm{Mmu}}{1} + 0.14 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vsk} &= \frac{\mathrm{Msk}}{1.1} + 0.03 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vbo} &= \frac{\mathrm{Mbo}}{1.3} + 0.07 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vgo} &= \frac{\mathrm{Mgo}}{1.04} + 0.0004 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Var} &= \mathrm{fVar} \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vve} &= \mathrm{fVve} \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vpo} &= \mathrm{fVpo} \cdot \mathrm{Vblood} \\[1ex]
f_{\mathrm{vas\_lu}} &= \frac{0.125 \cdot \mathrm{Vblood}}{\mathrm{Vlu}} \\[1ex]
\mathrm{LU}_{\mathrm{\_Vti}} &= \mathrm{Vlu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_lu}}\right) \\[1ex]
f_{\mathrm{int\_lu}} &= 0.2 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_lu}}\right) \\[1ex]
f_{\mathrm{vas\_he}} &= \frac{0.01 \cdot \mathrm{Vblood}}{\mathrm{Vhe}} \\[1ex]
\mathrm{HE}_{\mathrm{\_Vti}} &= \mathrm{Vhe} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_he}}\right) \\[1ex]
f_{\mathrm{int\_he}} &= 0.25 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_he}}\right) \\[1ex]
f_{\mathrm{vas\_br}} &= \frac{0.012 \cdot \mathrm{Vblood}}{\mathrm{Vbr}} \\[1ex]
\mathrm{BR}_{\mathrm{\_Vti}} &= \mathrm{Vbr} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_br}}\right) \\[1ex]
f_{\mathrm{int\_br}} &= 0.00500015684306283 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_br}}\right) \\[1ex]
f_{\mathrm{vas\_li}} &= \frac{0.1 \cdot \mathrm{Vblood}}{\mathrm{Vli}} \\[1ex]
f_{\mathrm{int\_li}} &= 0.230032362459547 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_li}}\right) \\[1ex]
f_{\mathrm{vas\_st}} &= \frac{0.01 \cdot \mathrm{Vblood}}{\mathrm{Vst}} \\[1ex]
\mathrm{ST}_{\mathrm{\_Vti}} &= \mathrm{Vst} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_st}}\right) \\[1ex]
f_{\mathrm{int\_st}} &= 0.0960016431603451 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_st}}\right) \\[1ex]
f_{\mathrm{vas\_si}} &= \frac{0.038 \cdot \mathrm{Vblood}}{\mathrm{Vsi}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_du}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}} \cdot \mathrm{Vsi} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_si}}\right) \cdot 0.0744792 \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_jej1}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}} \cdot \mathrm{Vsi} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_si}}\right) \cdot 0.186146 \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_jej2}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}} \cdot \mathrm{Vsi} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_si}}\right) \cdot 0.186146 \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_ile1}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}} \cdot \mathrm{Vsi} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_si}}\right) \cdot 0.276615 \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_ile2}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}} \cdot \mathrm{Vsi} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_si}}\right) \cdot 0.276615 \\[1ex]
f_{\mathrm{int\_si}} &= 0.0960021180831348 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_si}}\right) \\[1ex]
f_{\mathrm{vas\_la}} &= \frac{0.022 \cdot \mathrm{Vblood}}{\mathrm{Vla}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_cae}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}} \cdot \mathrm{Vla} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_la}}\right) \cdot 0.160969 \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_asc}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}} \cdot \mathrm{Vla} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_la}}\right) \cdot 0.160969 \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_tra}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}} \cdot \mathrm{Vla} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_la}}\right) \cdot 0.162393 \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_des}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}} \cdot \mathrm{Vla} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_la}}\right) \cdot 0.162393 \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_sig}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}} \cdot \mathrm{Vla} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_la}}\right) \cdot 0.176638 \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_rec}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_volume}} \cdot \mathrm{Vla} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_la}}\right) \cdot 0.176638 \\[1ex]
f_{\mathrm{int\_la}} &= 0.0959989365944437 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_la}}\right) \\[1ex]
f_{\mathrm{vas\_sp}} &= \frac{0.014 \cdot \mathrm{Vblood}}{\mathrm{Vsp}} \\[1ex]
\mathrm{SP}_{\mathrm{\_Vti}} &= \mathrm{Vsp} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sp}}\right) \\[1ex]
f_{\mathrm{int\_sp}} &= 0.255030487804878 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sp}}\right) \\[1ex]
f_{\mathrm{vas\_pa}} &= \frac{0.006 \cdot \mathrm{Vblood}}{\mathrm{Vpa}} \\[1ex]
\mathrm{PA}_{\mathrm{\_Vti}} &= \mathrm{Vpa} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_pa}}\right) \\[1ex]
f_{\mathrm{int\_pa}} &= 0.095999509142226 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_pa}}\right) \\[1ex]
f_{\mathrm{vas\_mu}} &= \frac{0.14 \cdot \mathrm{Vblood}}{\mathrm{Vmu}} \\[1ex]
\mathrm{MU}_{\mathrm{\_Vti}} &= \mathrm{Vmu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_mu}}\right) \\[1ex]
f_{\mathrm{int\_mu}} &= 0.150043587508333 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_mu}}\right) \\[1ex]
f_{\mathrm{vas\_sk}} &= \frac{0.03 \cdot \mathrm{Vblood}}{\mathrm{Vsk}} \\[1ex]
\mathrm{SK}_{\mathrm{\_Vti}} &= \mathrm{Vsk} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sk}}\right) \\[1ex]
f_{\mathrm{int\_sk}} &= 0.599997894005286 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sk}}\right) \\[1ex]
f_{\mathrm{vas\_bo}} &= \frac{0.07 \cdot \mathrm{Vblood}}{\mathrm{Vbo}} \\[1ex]
\mathrm{BO}_{\mathrm{\_Vti}} &= \mathrm{Vbo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_bo}}\right) \\[1ex]
f_{\mathrm{int\_bo}} &= 0.100002091875157 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_bo}}\right) \\[1ex]
f_{\mathrm{vas\_go}} &= \frac{0.0004 \cdot \mathrm{Vblood}}{\mathrm{Vgo}} \\[1ex]
\mathrm{GO}_{\mathrm{\_Vti}} &= \mathrm{Vgo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_go}}\right) \\[1ex]
f_{\mathrm{int\_go}} &= 0.0959988944873185 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_go}}\right) \\[1ex]
\mathrm{CO}_{\mathrm{base}} &= \mathrm{CO}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \cdot f_{\mathrm{cardiac\_function}} \\[1ex]
\mathrm{fcp}_{\mathrm{functional\_liver}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1018 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.8982 - 0.1128 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.7854 - 0.1199 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.6655 & \text{otherwise} \end{cases} \\[1ex]
f_{\mathrm{functional}} &= \mathrm{fcp}_{\mathrm{functional\_liver}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Vis}} &= \mathrm{Vli} \cdot f_{\mathrm{int\_li}} \cdot f_{\mathrm{functional}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Vic}} &= \mathrm{Vli} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}\right) \cdot f_{\mathrm{functional}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Vti}} &= \mathrm{Vli} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_li}}\right) \cdot f_{\mathrm{functional}} \\[1ex]
\mathrm{fcp}_{\mathrm{hepatic\_artery\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 + 0.3 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 1.3 + 1 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 2.3 + 1.1 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 3.4 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{kidney\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.12 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.88 - 0.23 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.65 - 0.17 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.48 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{cardiac\_index}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 + 0.099 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 1.099 + 0.111 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 1.21 + 0.15 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 1.36 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{gfr}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 + 0 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 1 - 0.3 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.7 - 0.34 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.36 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{albumin}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1355 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.8645 - 0.1847 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.6798 - 0.1906 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.4892 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{agp}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.4 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.6 - 0.0399999999999999 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.56 - 0.26 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.3 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{hematocrit}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.0768 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.9232 - 0.1821 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.7411 - 0.0179 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.7232 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{shunt}} &= \begin{cases} 0 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 0 + 0.399489795918367 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.399489795918367 + 0.298469387755102 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.697959183673469 + 0.114795918367347 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.812755102040816 & \text{otherwise} \end{cases} \\[1ex]
f_{\mathrm{shunt}} &= \mathrm{fcp}_{\mathrm{shunt}} \\[1ex]
\mathrm{fcp}_{\mathrm{cyp3a4}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.4019 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.5981 - 0.2532 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.3449 - 0.1499 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.195 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{cyp3a5}} &= \begin{cases} 1 & \text{if } \mathrm{CP}_{\mathrm{severity}} \leq 0 \\ 1 - 0.4719 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 1 \\ 0.5281 - 0.46742 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 2 \\ 0.06068 + 0.51712 \cdot \mathopen{}\left(\mathrm{CP}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{CP}_{\mathrm{severity}} < 3 \\ 0.5778 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fcp}_{\mathrm{rest\_flow}} &= 1 + \frac{\mathrm{fcp}_{\mathrm{cardiac\_index}} - 1 - \mathrm{fQli} \cdot \mathopen{}\left(\mathrm{fcp}_{\mathrm{hepatic\_artery\_flow}} - 1\right) - \mathrm{fQki} \cdot \mathopen{}\left(\mathrm{fcp}_{\mathrm{kidney\_flow}} - 1\right)}{\mathrm{fQhe} + \mathrm{fQmu} + \mathrm{fQsk} + \mathrm{fQad} + \mathrm{fQbo} + \mathrm{fQgo}} \\[1ex]
\mathrm{eGFR} &= 0.114467156025102 \cdot f_{\mathrm{renal\_function}} \\[1ex]
\mathrm{fckd}_{\mathrm{plasma\_protein}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.075 \\ 1 + \frac{0.45 \cdot \mathopen{}\left(0.075 - \mathrm{eGFR}\right)}{0.03} & \text{if } \mathrm{eGFR} \geq 0.045 \\ 1.45 + \frac{0.75 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 2.2 + \frac{0.3 \cdot \mathopen{}\left(0.0225 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 2.5 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{hematocrit}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 + \frac{-0.0651 \cdot \mathopen{}\left(0.09 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.075 \\ 0.9349 + \frac{-0.0491999999999999 \cdot \mathopen{}\left(0.075 - \mathrm{eGFR}\right)}{0.03} & \text{if } \mathrm{eGFR} \geq 0.045 \\ 0.8857 + \frac{-0.0948 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 0.7909 + \frac{-0.0803 \cdot \mathopen{}\left(0.0225 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 0.7106 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{kidney\_volume}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.075 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.045 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 1 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{kidney\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 + \frac{-0.2288 \cdot \mathopen{}\left(0.09 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.075 \\ 0.7712 + \frac{-0.2145 \cdot \mathopen{}\left(0.075 - \mathrm{eGFR}\right)}{0.03} & \text{if } \mathrm{eGFR} \geq 0.045 \\ 0.5567 + \frac{-0.1384 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 0.4183 + \frac{-0.0839 \cdot \mathopen{}\left(0.0225 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 0.3344 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{gastric\_emptying\_time}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.075 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.045 \\ 1 + \frac{0.6 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 1.6 & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 1.6 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{si\_transit\_time}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.075 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.045 \\ 1 + \frac{0.4 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 1.4 & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 1.4 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{cyp3a4}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.075 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.045 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 1 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{albumin}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 + \frac{-0.0346 \cdot \mathopen{}\left(0.09 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.075 \\ 0.9654 + \frac{-0.0346000000000001 \cdot \mathopen{}\left(0.075 - \mathrm{eGFR}\right)}{0.03} & \text{if } \mathrm{eGFR} \geq 0.045 \\ 0.9308 + \frac{-0.0187999999999999 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 0.912 + \frac{-0.0567000000000001 \cdot \mathopen{}\left(0.0225 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 0.8553 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fckd}_{\mathrm{albumin\_binding}} &= \begin{cases} 1 & \text{if } \mathrm{eGFR} \geq 0.09 \\ 1 & \text{if } \mathrm{eGFR} \geq 0.075 \\ 1 + \frac{-0.0590000000000001 \cdot \mathopen{}\left(0.075 - \mathrm{eGFR}\right)}{0.03} & \text{if } \mathrm{eGFR} \geq 0.045 \\ 0.941 + \frac{-0.102 \cdot \mathopen{}\left(0.045 - \mathrm{eGFR}\right)}{0.0225} & \text{if } \mathrm{eGFR} \geq 0.0225 \\ 0.839 + \frac{-0.17 \cdot \mathopen{}\left(0.0225 - \mathrm{eGFR}\right)}{0.015} & \text{if } \mathrm{eGFR} \geq 0.0075 \\ 0.669 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fhf}_{\mathrm{liver\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{HF}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1272 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 1 \\ 0.8728 - 0.1272 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 2 \\ 0.7456 - 0.2189 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 3 \\ 0.5267 - 0.0604999999999999 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 3\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 4 \\ 0.4662 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fhf}_{\mathrm{kidney\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{HF}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1208 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 1 \\ 0.8792 - 0.1208 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 2 \\ 0.7584 - 0.2092 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 3 \\ 0.5492 + 0.0806 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 3\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 4 \\ 0.6298 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fhf}_{\mathrm{peripheral\_flow}} &= \begin{cases} 1 & \text{if } \mathrm{HF}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1756 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 1 \\ 0.8244 - 0.1756 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 1\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 2 \\ 0.6488 - 0.0779000000000001 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 2\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 3 \\ 0.5709 - 0.1055 \cdot \mathopen{}\left(\mathrm{HF}_{\mathrm{severity}} - 3\right) & \text{if } \mathrm{HF}_{\mathrm{severity}} < 4 \\ 0.4654 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fca}_{\mathrm{albumin}} &= \begin{cases} 1 & \text{if } \mathrm{CA}_{\mathrm{severity}} \leq 0 \\ 1 - 0.2 \cdot \mathopen{}\left(\mathrm{CA}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CA}_{\mathrm{severity}} < 1 \\ 0.8 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fca}_{\mathrm{agp}} &= \begin{cases} 1 & \text{if } \mathrm{CA}_{\mathrm{severity}} \leq 0 \\ 1 + 0.77 \cdot \mathopen{}\left(\mathrm{CA}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CA}_{\mathrm{severity}} < 1 \\ 1.77 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fca}_{\mathrm{hematocrit}} &= \begin{cases} 1 & \text{if } \mathrm{CA}_{\mathrm{severity}} \leq 0 \\ 1 - 0.1 \cdot \mathopen{}\left(\mathrm{CA}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CA}_{\mathrm{severity}} < 1 \\ 0.9 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fca}_{\mathrm{li\_cyp3a4}} &= \begin{cases} 1 & \text{if } \mathrm{CA}_{\mathrm{severity}} \leq 0 \\ 1 - 0.3 \cdot \mathopen{}\left(\mathrm{CA}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CA}_{\mathrm{severity}} < 1 \\ 0.7 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fca}_{\mathrm{si\_cyp3a4}} &= \begin{cases} 1 & \text{if } \mathrm{CA}_{\mathrm{severity}} \leq 0 \\ 1 - 0.3 \cdot \mathopen{}\left(\mathrm{CA}_{\mathrm{severity}} - 0\right) & \text{if } \mathrm{CA}_{\mathrm{severity}} < 1 \\ 0.7 & \text{otherwise} \end{cases} \\[1ex]
\mathrm{fimp}_{\mathrm{Qhe}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \\[1ex]
\mathrm{Qhe} &= \mathrm{fQhe} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qhe}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qbr}} &= 1 \\[1ex]
\mathrm{Qbr} &= \mathrm{fQbr} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qbr}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qli}} &= \mathrm{fcp}_{\mathrm{hepatic\_artery\_flow}} \cdot \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qli} &= \mathrm{fQli} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qli}} \\[1ex]
\mathrm{Qha} &= \mathrm{Qli} \\[1ex]
\mathrm{fimp}_{\mathrm{Qki}} &= \mathrm{fcp}_{\mathrm{kidney\_flow}} \cdot \mathrm{fckd}_{\mathrm{kidney\_flow}} \cdot \mathrm{fhf}_{\mathrm{kidney\_flow}} \\[1ex]
\mathrm{Qki} &= \mathrm{fQki} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qki}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qst}} &= \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qst} &= \mathrm{fQst} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qst}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qsi}} &= \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qsi} &= \mathrm{fQsi} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qsi}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qla}} &= \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qla} &= \mathrm{fQla} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qla}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qsp}} &= \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qsp} &= \mathrm{fQsp} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qsp}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qpa}} &= \mathrm{fhf}_{\mathrm{liver\_flow}} \\[1ex]
\mathrm{Qpa} &= \mathrm{fQpa} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qpa}} \\[1ex]
\mathrm{Qpo} &= \mathrm{Qst} + \mathrm{Qsi} + \mathrm{Qla} + \mathrm{Qsp} \\
&\quad {} + \mathrm{Qpa} \\[1ex]
\mathrm{Qh} &= \mathrm{Qha} + \mathrm{Qpo} \\[1ex]
\mathrm{fimp}_{\mathrm{Qmu}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \cdot \mathrm{fhf}_{\mathrm{peripheral\_flow}} \\[1ex]
\mathrm{Qmu} &= \mathrm{fQmu} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qmu}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qsk}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \cdot \mathrm{fhf}_{\mathrm{peripheral\_flow}} \\[1ex]
\mathrm{Qsk} &= \mathrm{fQsk} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qsk}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qad}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \cdot \mathrm{fhf}_{\mathrm{peripheral\_flow}} \\[1ex]
\mathrm{Qad} &= \mathrm{fQad} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qad}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qbo}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \\[1ex]
\mathrm{Qbo} &= \mathrm{fQbo} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qbo}} \\[1ex]
\mathrm{fimp}_{\mathrm{Qgo}} &= \mathrm{fcp}_{\mathrm{rest\_flow}} \\[1ex]
\mathrm{Qgo} &= \mathrm{fQgo} \cdot \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{Qgo}} \\[1ex]
\mathrm{fimp}_{\mathrm{CO}} &= 1 + \mathrm{fQbr} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qbr}} - 1\right) + \mathrm{fQli} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qli}} - 1\right) + \mathrm{fQki} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qki}} - 1\right) \\
&\quad {} + \mathrm{fQst} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qst}} - 1\right) + \mathrm{fQsi} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qsi}} - 1\right) + \mathrm{fQla} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qla}} - 1\right) + \mathrm{fQsp} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qsp}} - 1\right) \\
&\quad {} + \mathrm{fQpa} \cdot \mathopen{}\left(\mathrm{fimp}_{\mathrm{Qpa}} - 1\right) + \mathopen{}\left(\mathrm{fQhe} + \mathrm{fQbo} + \mathrm{fQgo}\right) \cdot \mathopen{}\left(\mathrm{fcp}_{\mathrm{rest\_flow}} - 1\right) + \mathopen{}\left(\mathrm{fQmu} + \mathrm{fQsk} + \mathrm{fQad}\right) \cdot \mathopen{}\left(\mathrm{fcp}_{\mathrm{rest\_flow}} \cdot \mathrm{fhf}_{\mathrm{peripheral\_flow}} - 1\right) \\[1ex]
\mathrm{CO} &= \mathrm{CO}_{\mathrm{base}} \cdot \mathrm{fimp}_{\mathrm{CO}} \\[1ex]
\mathrm{Qlu} &= \mathrm{CO} \\[1ex]
\mathrm{fimp}_{\mathrm{GFR}} &= \mathrm{fcp}_{\mathrm{gfr}} \cdot \mathrm{fhf}_{\mathrm{kidney\_flow}} \\[1ex]
\mathrm{GFR}_{\mathrm{base}} &= \frac{\mathrm{GFR}_{\mathrm{ref}} \cdot \mathrm{BSA}}{1.88918819606715} \cdot \mathrm{fage}_{\mathrm{GFR}} \cdot \mathrm{fimp}_{\mathrm{GFR}} \\[1ex]
\mathrm{GFR} &= \mathrm{GFR}_{\mathrm{base}} \cdot f_{\mathrm{renal\_function}} \\[1ex]
\mathrm{fimp}_{\mathrm{HCT}} &= \mathrm{fcp}_{\mathrm{hematocrit}} \cdot \mathrm{fckd}_{\mathrm{hematocrit}} \cdot \mathrm{fca}_{\mathrm{hematocrit}} \\[1ex]
\mathrm{HCT} &= \mathrm{HCT}_{\mathrm{ref}} \cdot \mathrm{fimp}_{\mathrm{HCT}} \\[1ex]
\mathrm{Var}_{\mathrm{pl}} &= \mathrm{Var} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{Var}_{\mathrm{bc}} &= \mathrm{Var} \cdot \mathrm{HCT} \\[1ex]
\mathrm{Vve}_{\mathrm{pl}} &= \mathrm{Vve} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{Vve}_{\mathrm{bc}} &= \mathrm{Vve} \cdot \mathrm{HCT} \\[1ex]
\mathrm{Vpo}_{\mathrm{pl}} &= \mathrm{Vpo} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{Vpo}_{\mathrm{bc}} &= \mathrm{Vpo} \cdot \mathrm{HCT} \\[1ex]
\mathrm{LU}_{\mathrm{\_Vpl}} &= \mathrm{Vlu} \cdot f_{\mathrm{vas\_lu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{HE}_{\mathrm{\_Vpl}} &= \mathrm{Vhe} \cdot f_{\mathrm{vas\_he}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{BR}_{\mathrm{\_Vpl}} &= \mathrm{Vbr} \cdot f_{\mathrm{vas\_br}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{LI}_{\mathrm{\_Vpl}} &= \mathrm{Vli} \cdot f_{\mathrm{vas\_li}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{ST}_{\mathrm{\_Vpl}} &= \mathrm{Vst} \cdot f_{\mathrm{vas\_st}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{SP}_{\mathrm{\_Vpl}} &= \mathrm{Vsp} \cdot f_{\mathrm{vas\_sp}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{PA}_{\mathrm{\_Vpl}} &= \mathrm{Vpa} \cdot f_{\mathrm{vas\_pa}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{MU}_{\mathrm{\_Vpl}} &= \mathrm{Vmu} \cdot f_{\mathrm{vas\_mu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{SK}_{\mathrm{\_Vpl}} &= \mathrm{Vsk} \cdot f_{\mathrm{vas\_sk}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{BO}_{\mathrm{\_Vpl}} &= \mathrm{Vbo} \cdot f_{\mathrm{vas\_bo}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{GO}_{\mathrm{\_Vpl}} &= \mathrm{Vgo} \cdot f_{\mathrm{vas\_go}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{fimp}_{\mathrm{Mki}} &= \mathrm{fckd}_{\mathrm{kidney\_volume}} \\[1ex]
\mathrm{Mki} &= \mathrm{Mki}_{\mathrm{ref}} \cdot \mathrm{SV}_{\mathrm{tis}} \cdot \mathrm{fimp}_{\mathrm{Mki}} \\[1ex]
\mathrm{Mlean} &= \mathrm{Mlu} + \mathrm{Mhe} + \mathrm{Mbr} + \mathrm{Mli} \\
&\quad {} + \mathrm{Mki} + \mathrm{Mst} + \mathrm{Msi} + \mathrm{Mla} \\
&\quad {} + \mathrm{Msp} + \mathrm{Mpa} + \mathrm{Mmu} + \mathrm{Msk} \\
&\quad {} + \mathrm{Mbo} + \mathrm{Mgo} \\[1ex]
\mathrm{Mad} &= \mathrm{BW} - \mathrm{Mlean} - \mathrm{Vblood} \cdot 1.06 \\[1ex]
\mathrm{Vki} &= \frac{\mathrm{Mki}}{1.05} + 0.02 \cdot \mathrm{Vblood} \\[1ex]
\mathrm{Vad} &= \frac{\mathrm{Mad}}{1} + 0.05 \cdot \mathrm{Vblood} \\[1ex]
f_{\mathrm{vas\_ki}} &= \frac{0.02 \cdot \mathrm{Vblood}}{\mathrm{Vki}} \\[1ex]
\mathrm{KI}_{\mathrm{\_Vpl}} &= \mathrm{Vki} \cdot f_{\mathrm{vas\_ki}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{KI}_{\mathrm{\_Vti}} &= \mathrm{Vki} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ki}}\right) \\[1ex]
f_{\mathrm{int\_ki}} &= 0.164990486545257 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ki}}\right) \\[1ex]
f_{\mathrm{vas\_ad}} &= \frac{0.05 \cdot \mathrm{Vblood}}{\mathrm{Vad}} \\[1ex]
\mathrm{AD}_{\mathrm{\_Vpl}} &= \mathrm{Vad} \cdot f_{\mathrm{vas\_ad}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{AD}_{\mathrm{\_Vti}} &= \mathrm{Vad} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ad}}\right) \\[1ex]
f_{\mathrm{int\_ad}} &= 0.140013237615193 \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ad}}\right) \\[1ex]
\mathrm{fimp}_{\mathrm{albumin}} &= \mathrm{fcp}_{\mathrm{albumin}} \cdot \mathrm{fca}_{\mathrm{albumin}} \\[1ex]
\mathrm{fimp}_{\mathrm{agp}} &= \mathrm{fcp}_{\mathrm{agp}} \cdot \mathrm{fca}_{\mathrm{agp}} \\[1ex]
\mathrm{fimp}_{\mathrm{plasma\_protein}} &= \mathrm{fckd}_{\mathrm{plasma\_protein}} \\[1ex]
\mathrm{fimp}_{\mathrm{t\_stomach}} &= \mathrm{fckd}_{\mathrm{gastric\_emptying\_time}} \\[1ex]
\mathrm{fimp}_{\mathrm{t\_si}} &= \mathrm{fckd}_{\mathrm{si\_transit\_time}} \\[1ex]
\mathrm{fimp}_{\mathrm{albumin\_ckd}} &= \mathrm{fckd}_{\mathrm{albumin}} \cdot \mathrm{fckd}_{\mathrm{albumin\_binding}} \\[1ex]
\mathrm{fimp}_{\mathrm{li\_cyp3a4}} &= \mathrm{fcp}_{\mathrm{cyp3a4}} \cdot \mathopen{}\left(1 + \mathrm{CKD}_{\mathrm{hepatic}} \cdot \mathopen{}\left(\mathrm{fckd}_{\mathrm{cyp3a4}} - 1\right)\right) \cdot \mathrm{fca}_{\mathrm{li\_cyp3a4}} \\[1ex]
\mathrm{fimp}_{\mathrm{li\_cyp3a5}} &= \mathrm{fcp}_{\mathrm{cyp3a5}} \\[1ex]
\mathrm{fimp}_{\mathrm{si\_cyp3a4}} &= \mathrm{fca}_{\mathrm{si\_cyp3a4}} \\[1ex]
\mathrm{fu}_{\mathrm{rap}} &= \frac{1}{1 + \frac{\mathrm{fimp}_{\mathrm{albumin}} \cdot \mathrm{fimp}_{\mathrm{albumin\_ckd}} \cdot \mathopen{}\left(1 - \mathrm{fu}_{\mathrm{ref\_rap}}\right)}{\mathrm{fu}_{\mathrm{ref\_rap}}}} \\[1ex]
\mathrm{BP}_{\mathrm{rap}} &= 1 - \mathrm{HCT} + \mathrm{HCT} \cdot \mathrm{Kbc}_{\mathrm{rap}} \\[1ex]
\mathrm{Var}_{\mathrm{pl\_rap}} &= \mathrm{Var} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{Vve}_{\mathrm{pl\_rap}} &= \mathrm{Vve} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{Vpo}_{\mathrm{pl\_rap}} &= \mathrm{Vpo} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{LU}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vlu} \cdot f_{\mathrm{vas\_lu}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{HE}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vhe} \cdot f_{\mathrm{vas\_he}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{BR}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vbr} \cdot f_{\mathrm{vas\_br}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vli} \cdot f_{\mathrm{vas\_li}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{KI}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vki} \cdot f_{\mathrm{vas\_ki}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{ST}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vst} \cdot f_{\mathrm{vas\_st}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{SP}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vsp} \cdot f_{\mathrm{vas\_sp}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{PA}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vpa} \cdot f_{\mathrm{vas\_pa}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{MU}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vmu} \cdot f_{\mathrm{vas\_mu}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{SK}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vsk} \cdot f_{\mathrm{vas\_sk}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{AD}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vad} \cdot f_{\mathrm{vas\_ad}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{BO}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vbo} \cdot f_{\mathrm{vas\_bo}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{GO}_{\mathrm{\_Vpl\_rap}} &= \mathrm{Vgo} \cdot f_{\mathrm{vas\_go}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{fu}_{\mathrm{rap\_m}} &= \mathrm{fu}_{\mathrm{ref\_rap\_m}} \\[1ex]
\mathrm{BP}_{\mathrm{rap\_m}} &= 1 - \mathrm{HCT} + \mathrm{HCT} \cdot \mathrm{Kbc}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Var}_{\mathrm{pl\_rap\_m}} &= \mathrm{Var} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Vve}_{\mathrm{pl\_rap\_m}} &= \mathrm{Vve} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Vpo}_{\mathrm{pl\_rap\_m}} &= \mathrm{Vpo} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{LU}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vlu} \cdot f_{\mathrm{vas\_lu}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{HE}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vhe} \cdot f_{\mathrm{vas\_he}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{BR}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vbr} \cdot f_{\mathrm{vas\_br}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vli} \cdot f_{\mathrm{vas\_li}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{KI}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vki} \cdot f_{\mathrm{vas\_ki}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{ST}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vst} \cdot f_{\mathrm{vas\_st}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{SP}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vsp} \cdot f_{\mathrm{vas\_sp}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{PA}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vpa} \cdot f_{\mathrm{vas\_pa}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{MU}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vmu} \cdot f_{\mathrm{vas\_mu}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{SK}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vsk} \cdot f_{\mathrm{vas\_sk}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{AD}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vad} \cdot f_{\mathrm{vas\_ad}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{BO}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vbo} \cdot f_{\mathrm{vas\_bo}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{GO}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{Vgo} \cdot f_{\mathrm{vas\_go}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{fabs}_{\mathrm{rap}} &= \mathrm{fabs}_{\mathrm{ref\_rap}} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{fabs\_fed\_rap}} - 1\right)\right) \\[1ex]
\mathrm{IVDOSE}_{\mathrm{rap}} &= 0 \\[1ex]
\mathrm{PODOSE}_{\mathrm{rap}} &= 0 \\[1ex]
\mathrm{LU}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vlu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_lu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{HE}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vhe} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_he}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{BR}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vbr} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_br}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{LI}_{\mathrm{\_PS\_rap}} &= \mathrm{LI}_{\mathrm{\_kps\_rap}} \cdot \mathrm{Vli} \cdot f_{\mathrm{functional}} \\[1ex]
\mathrm{LI}_{\mathrm{\_K\_int\_pls\_rap\_m}} &= \mathopen{}\left(\mathrm{LI}_{\mathrm{\_f\_water\_int}} + \mathrm{LI}_{\mathrm{\_r\_protein\_int\_pls}} \cdot \mathopen{}\left(\frac{1}{\mathrm{fu}_{\mathrm{rap\_m}}} - \mathrm{LI}_{\mathrm{\_f\_water\_pls}}\right)\right) \cdot \mathrm{fu}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_rap\_m}} &= \begin{cases} \frac{\mathrm{Kp}_{\mathrm{rap\_m}} \cdot \mathopen{}\left(f_{\mathrm{int\_li}} + 1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}\right) - f_{\mathrm{int\_li}} \cdot \mathrm{LI}_{\mathrm{\_K\_int\_pls\_rap\_m}}}{1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}} & \text{if } \frac{\mathrm{Kp}_{\mathrm{rap\_m}} \cdot \mathopen{}\left(f_{\mathrm{int\_li}} + 1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}\right) - f_{\mathrm{int\_li}} \cdot \mathrm{LI}_{\mathrm{\_K\_int\_pls\_rap\_m}}}{1 - f_{\mathrm{vas\_li}} - f_{\mathrm{int\_li}}} > 10^{-6} \\ 10^{-6} & \text{otherwise} \end{cases} \\[1ex]
\mathrm{LI}_{\mathrm{\_PS\_vas}} &= \mathrm{LI}_{\mathrm{\_k\_vas}} \cdot \mathrm{Vli} \\[1ex]
\mathrm{LI}_{\mathrm{\_PS\_rap\_m}} &= \mathrm{LI}_{\mathrm{\_kps\_rap\_m}} \cdot \mathrm{Vli} \cdot f_{\mathrm{functional}} \\[1ex]
\mathrm{LI}_{\mathrm{\_RAP2RX5\_k\_ratio}} &= r_{\mathrm{cyp3a5\_rap}} \cdot g_{\mathrm{cyp3a5}} \\[1ex]
\mathrm{LI}_{\mathrm{\_RAP2RX5\_k}} &= \mathrm{LI}_{\mathrm{\_RAP2RX5\_k\_ratio}} \cdot \mathrm{LI}_{\mathrm{\_RAP2RX\_k}} \\[1ex]
\mathrm{KI}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vki} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ki}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{ST}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vst} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_st}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Vgu}} &= \mathrm{Vsi} + \mathrm{Vla} \\[1ex]
\mathrm{GU}_{\mathrm{\_f\_vas\_gu}} &= \frac{\mathrm{Vsi} \cdot f_{\mathrm{vas\_si}} + \mathrm{Vla} \cdot f_{\mathrm{vas\_la}}}{\mathrm{GU}_{\mathrm{\_Vgu}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Vpl}} &= \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathrm{GU}_{\mathrm{\_f\_vas\_gu}} \cdot \mathopen{}\left(1 - \mathrm{HCT}\right) \\[1ex]
\mathrm{GU}_{\mathrm{\_Vti}} &= \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathopen{}\left(1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}}\right) \\[1ex]
\mathrm{GU}_{\mathrm{\_Vpl\_rap}} &= \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathrm{GU}_{\mathrm{\_f\_vas\_gu}} \cdot \mathrm{BP}_{\mathrm{rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Vpl\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathrm{GU}_{\mathrm{\_f\_vas\_gu}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_du}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}} \cdot \mathrm{Qsi} \cdot 0.0744792 \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_jej1}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}} \cdot \mathrm{Qsi} \cdot 0.186146 \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_jej2}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}} \cdot \mathrm{Qsi} \cdot 0.186146 \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_ile1}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}} \cdot \mathrm{Qsi} \cdot 0.276615 \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_ile2}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}} \cdot \mathrm{Qsi} \cdot 0.276615 \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_cae}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}} \cdot \mathrm{Qla} \cdot 0.160969 \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_asc}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}} \cdot \mathrm{Qla} \cdot 0.160969 \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_tra}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}} \cdot \mathrm{Qla} \cdot 0.162393 \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_des}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}} \cdot \mathrm{Qla} \cdot 0.162393 \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_sig}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}} \cdot \mathrm{Qla} \cdot 0.176638 \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_rec}} &= \mathrm{GU}_{\mathrm{\_f\_mucosa\_flow}} \cdot \mathrm{Qla} \cdot 0.176638 \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_total}} &= \mathrm{GU}_{\mathrm{\_Vmu\_du}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} \\
&\quad {} + \mathrm{GU}_{\mathrm{\_Vmu\_ile2}} + \mathrm{GU}_{\mathrm{\_Vmu\_cae}} + \mathrm{GU}_{\mathrm{\_Vmu\_asc}} + \mathrm{GU}_{\mathrm{\_Vmu\_tra}} \\
&\quad {} + \mathrm{GU}_{\mathrm{\_Vmu\_des}} + \mathrm{GU}_{\mathrm{\_Vmu\_sig}} + \mathrm{GU}_{\mathrm{\_Vmu\_rec}} \\[1ex]
\mathrm{GU}_{\mathrm{\_f\_wall}} &= 1 - \frac{\mathrm{GU}_{\mathrm{\_Vmu\_total}}}{\mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathopen{}\left(1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}}\right)} \\[1ex]
\mathrm{GU}_{\mathrm{\_Vti\_wall}} &= \mathrm{GU}_{\mathrm{\_Vti}} \cdot \mathrm{GU}_{\mathrm{\_f\_wall}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qmu\_total}} &= \mathrm{GU}_{\mathrm{\_Qmu\_du}} + \mathrm{GU}_{\mathrm{\_Qmu\_jej1}} + \mathrm{GU}_{\mathrm{\_Qmu\_jej2}} + \mathrm{GU}_{\mathrm{\_Qmu\_ile1}} \\
&\quad {} + \mathrm{GU}_{\mathrm{\_Qmu\_ile2}} + \mathrm{GU}_{\mathrm{\_Qmu\_cae}} + \mathrm{GU}_{\mathrm{\_Qmu\_asc}} + \mathrm{GU}_{\mathrm{\_Qmu\_tra}} \\
&\quad {} + \mathrm{GU}_{\mathrm{\_Qmu\_des}} + \mathrm{GU}_{\mathrm{\_Qmu\_sig}} + \mathrm{GU}_{\mathrm{\_Qmu\_rec}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgu}} &= \mathrm{Qsi} + \mathrm{Qla} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgu\_wall}} &= \mathrm{GU}_{\mathrm{\_Qgu}} - \mathrm{GU}_{\mathrm{\_Qmu\_total}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_Vgu}} \cdot \mathopen{}\left(1 - \mathrm{GU}_{\mathrm{\_f\_vas\_gu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_K\_mu\_rap}} &= \mathrm{Kp}_{\mathrm{rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Vmu\_si}} &= \mathrm{GU}_{\mathrm{\_Vmu\_du}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} \\
&\quad {} + \mathrm{GU}_{\mathrm{\_Vmu\_ile2}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_du\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_du}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_du\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_du}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_du\_rap}}}{\mathrm{GU}_{\mathrm{\_Qmu\_du}} \cdot \mathrm{BP}_{\mathrm{rap}} + \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_du\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_jej1\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej1}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_jej1\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_jej1}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_jej1\_rap}}}{\mathrm{GU}_{\mathrm{\_Qmu\_jej1}} \cdot \mathrm{BP}_{\mathrm{rap}} + \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_jej1\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_jej2\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej2}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_jej2\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_jej2}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_jej2\_rap}}}{\mathrm{GU}_{\mathrm{\_Qmu\_jej2}} \cdot \mathrm{BP}_{\mathrm{rap}} + \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_jej2\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_ile1\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile1}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_ile1\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_ile1}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_ile1\_rap}}}{\mathrm{GU}_{\mathrm{\_Qmu\_ile1}} \cdot \mathrm{BP}_{\mathrm{rap}} + \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_ile1\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_ile2\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_ile2\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_ile2}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_ile2\_rap}}}{\mathrm{GU}_{\mathrm{\_Qmu\_ile2}} \cdot \mathrm{BP}_{\mathrm{rap}} + \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_ile2\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_cae\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_cae}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_cae\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_cae}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_cae\_rap}}}{\mathrm{GU}_{\mathrm{\_Qmu\_cae}} \cdot \mathrm{BP}_{\mathrm{rap}} + \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_cae\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_asc\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_asc}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_asc\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_asc}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_asc\_rap}}}{\mathrm{GU}_{\mathrm{\_Qmu\_asc}} \cdot \mathrm{BP}_{\mathrm{rap}} + \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_asc\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_tra\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_tra}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_tra\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_tra}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_tra\_rap}}}{\mathrm{GU}_{\mathrm{\_Qmu\_tra}} \cdot \mathrm{BP}_{\mathrm{rap}} + \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_tra\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_des\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_des}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_des\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_des}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_des\_rap}}}{\mathrm{GU}_{\mathrm{\_Qmu\_des}} \cdot \mathrm{BP}_{\mathrm{rap}} + \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_des\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_sig\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_sig}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_sig\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_sig}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_sig\_rap}}}{\mathrm{GU}_{\mathrm{\_Qmu\_sig}} \cdot \mathrm{BP}_{\mathrm{rap}} + \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_sig\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_rec\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_rec}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_rec\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_rec}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_rec\_rap}}}{\mathrm{GU}_{\mathrm{\_Qmu\_rec}} \cdot \mathrm{BP}_{\mathrm{rap}} + \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_rec\_rap}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}} &= 1 \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_du\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_du}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_du\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_du}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_du\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Qmu\_du}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} + \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_du\_rap\_m}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_jej1\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej1}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_jej1\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_jej1}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_jej1\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Qmu\_jej1}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} + \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_jej1\_rap\_m}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_jej2\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej2}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_jej2\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_jej2}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_jej2\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Qmu\_jej2}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} + \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_jej2\_rap\_m}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_ile1\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile1}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_ile1\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_ile1}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_ile1\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Qmu\_ile1}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} + \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_ile1\_rap\_m}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_ile2\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_ile2\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_ile2}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_ile2\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Qmu\_ile2}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} + \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_ile2\_rap\_m}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_cae\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_cae}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_cae\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_cae}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_cae\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Qmu\_cae}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} + \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_cae\_rap\_m}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_asc\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_asc}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_asc\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_asc}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_asc\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Qmu\_asc}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} + \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_asc\_rap\_m}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_tra\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_tra}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_tra\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_tra}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_tra\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Qmu\_tra}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} + \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_tra\_rap\_m}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_des\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_des}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_des\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_des}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_des\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Qmu\_des}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} + \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_des\_rap\_m}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_sig\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_sig}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_sig\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_sig}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_sig\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Qmu\_sig}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} + \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_sig\_rap\_m}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_PS\_mu\_rec\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_PS\_mu\_ref\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Vmu\_rec}}}{\mathrm{GU}_{\mathrm{\_Vmu\_si}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Qgut\_rec\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qmu\_rec}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_rec\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Qmu\_rec}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} + \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_PS\_mu\_rec\_rap\_m}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_w\_cyp3a4\_du}} &= \frac{31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_du}}}{31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_du}} + 31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + 24 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + 17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} + 17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_w\_cyp3a4\_jej1}} &= \frac{31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej1}}}{31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_du}} + 31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + 24 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + 17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} + 17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_w\_cyp3a4\_jej2}} &= \frac{24 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej2}}}{31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_du}} + 31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + 24 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + 17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} + 17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_w\_cyp3a4\_ile1}} &= \frac{17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile1}}}{31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_du}} + 31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + 24 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + 17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} + 17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_w\_cyp3a4\_ile2}} &= \frac{17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}}{31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_du}} + 31 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + 24 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + 17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} + 17 \cdot \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_w\_uniform\_du}} &= \frac{\mathrm{GU}_{\mathrm{\_Vmu\_du}}}{\mathrm{GU}_{\mathrm{\_Vmu\_du}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_RAP2RX5GU\_k\_ratio}} &= r_{\mathrm{cyp3a5\_rap}} \cdot g_{\mathrm{cyp3a5}} \\[1ex]
\mathrm{GU}_{\mathrm{\_RAP2RX5GU\_k}} &= \mathrm{GU}_{\mathrm{\_RAP2RX5GU\_k\_ratio}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RXGU\_k}} \\[1ex]
\mathrm{GU}_{\mathrm{\_w\_uniform\_jej1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vmu\_jej1}}}{\mathrm{GU}_{\mathrm{\_Vmu\_du}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_w\_uniform\_jej2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vmu\_jej2}}}{\mathrm{GU}_{\mathrm{\_Vmu\_du}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_w\_uniform\_ile1}} &= \frac{\mathrm{GU}_{\mathrm{\_Vmu\_ile1}}}{\mathrm{GU}_{\mathrm{\_Vmu\_du}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_w\_uniform\_ile2}} &= \frac{\mathrm{GU}_{\mathrm{\_Vmu\_ile2}}}{\mathrm{GU}_{\mathrm{\_Vmu\_du}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej1}} + \mathrm{GU}_{\mathrm{\_Vmu\_jej2}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile1}} + \mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \\[1ex]
\mathrm{GU}_{\mathrm{\_RAPPG\_k}} &= \mathrm{GU}_{\mathrm{\_RAPPG\_k\_ratio}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RXGU\_k}} \\[1ex]
T_{\mathrm{st\_eff}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st}} + \mathrm{FED} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st\_fed}} - \mathrm{GU}_{\mathrm{\_T\_st}}\right)\right) \cdot \mathrm{fimp}_{\mathrm{t\_stomach}} \\[1ex]
\mathrm{SP}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vsp} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sp}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{PA}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vpa} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_pa}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{MU}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vmu} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_mu}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{SK}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vsk} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_sk}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{AD}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vad} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_ad}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{BO}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vbo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_bo}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}} \\[1ex]
\mathrm{GO}_{\mathrm{\_PS\_rap}} &= \frac{\mathrm{ftissue}_{\mathrm{rap}} \cdot \mathrm{Vgo} \cdot \mathopen{}\left(1 - f_{\mathrm{vas\_go}}\right)}{\mathrm{Vti}_{\mathrm{total\_ref\_rap}}}
\end{aligned}
$$

The assignment rules hold at every time $t$:

$$
\begin{aligned}
\mathrm{Kiv}_{\mathrm{rap}} &= \frac{\ln\mathopen{}\left(2\right)}{\mathrm{ti}_{\mathrm{rap}}} \cdot 60 \\[1ex]
\mathrm{Car}_{\mathrm{free\_rap}} &= \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
\mathrm{Car}_{\mathrm{blood\_rap}} &= \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
\mathrm{Cve}_{\mathrm{free\_rap}} &= \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{Cve}_{\mathrm{rap}} \\[1ex]
\mathrm{Cve}_{\mathrm{blood\_rap}} &= \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cve}_{\mathrm{rap}} \\[1ex]
\mathrm{Cpo}_{\mathrm{free\_rap}} &= \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{Cpo}_{\mathrm{rap}} \\[1ex]
\mathrm{Cpo}_{\mathrm{blood\_rap}} &= \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cpo}_{\mathrm{rap}} \\[1ex]
\mathrm{Car}_{\mathrm{free\_rap\_m}} &= \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Car}_{\mathrm{blood\_rap\_m}} &= \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Cve}_{\mathrm{free\_rap\_m}} &= \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{Cve}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Cve}_{\mathrm{blood\_rap\_m}} &= \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cve}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Cpo}_{\mathrm{free\_rap\_m}} &= \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{Cpo}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Cpo}_{\mathrm{blood\_rap\_m}} &= \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cpo}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Afeces}_{\mathrm{raptot}} &= \mathrm{Afeces}_{\mathrm{rap}} + \mathrm{Afeces}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{lu\_rap}} &= \mathrm{LU}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{LU}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{LU}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{lu\_rap\_m}} &= \mathrm{LU}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{he\_rap}} &= \mathrm{HE}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{HE}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{HE}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{he\_rap\_m}} &= \mathrm{HE}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{br\_rap}} &= \mathrm{BR}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{BR}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{BR}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{br\_rap\_m}} &= \mathrm{BR}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{li\_rap}} &= \mathrm{LI}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{Chv}_{\mathrm{rap}} &= \frac{\mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qh} \cdot \mathrm{Cout}_{\mathrm{li\_rap}} + f_{\mathrm{shunt}} \cdot \mathopen{}\left(\mathrm{Qha} \cdot \mathrm{Car}_{\mathrm{rap}} + \mathrm{Qpo} \cdot \mathrm{Cpo}_{\mathrm{rap}}\right)}{\mathrm{Qh}} \\[1ex]
\mathrm{Chv}_{\mathrm{free\_rap}} &= \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{Chv}_{\mathrm{rap}} \\[1ex]
\mathrm{Chv}_{\mathrm{blood\_rap}} &= \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Chv}_{\mathrm{rap}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{LI}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{li\_rap\_m}} &= \mathrm{LI}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Chv}_{\mathrm{rap\_m}} &= \frac{\mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qh} \cdot \mathrm{Cout}_{\mathrm{li\_rap\_m}} + f_{\mathrm{shunt}} \cdot \mathopen{}\left(\mathrm{Qha} \cdot \mathrm{Car}_{\mathrm{rap\_m}} + \mathrm{Qpo} \cdot \mathrm{Cpo}_{\mathrm{rap\_m}}\right)}{\mathrm{Qh}} \\[1ex]
\mathrm{Chv}_{\mathrm{free\_rap\_m}} &= \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{Chv}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Chv}_{\mathrm{blood\_rap\_m}} &= \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Chv}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Cu\_is\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_rap\_m}}} \cdot \mathrm{LI}_{\mathrm{\_Cis\_rap\_m}} \\[1ex]
\mathrm{LI}_{\mathrm{\_Cu\_ic\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_rap\_m}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{ki\_rap}} &= \mathrm{KI}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{KI}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{KI}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{ki\_rap\_m}} &= \mathrm{KI}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{st\_rap}} &= \mathrm{ST}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{ST}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{ST}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{st\_rap\_m}} &= \mathrm{ST}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{si\_rap}} &= \mathrm{GU}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_du\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_jej1\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_jej2\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_ile1\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_ile2\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_cae\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_asc\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_tra\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_des\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_des\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_sig\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_rec\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{si\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_du\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_jej1\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_jej2\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_ile1\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_ile2\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_cae\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_asc\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_tra\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_des\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_des\_rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_sig\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap\_m}} \\[1ex]
\mathrm{GU}_{\mathrm{\_Cu\_mu\_rec\_rap\_m}} &= \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{sp\_rap}} &= \mathrm{SP}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{SP}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{SP}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{sp\_rap\_m}} &= \mathrm{SP}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{pa\_rap}} &= \mathrm{PA}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{PA}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{PA}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{pa\_rap\_m}} &= \mathrm{PA}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{mu\_rap}} &= \mathrm{MU}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{MU}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{MU}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{mu\_rap\_m}} &= \mathrm{MU}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{sk\_rap}} &= \mathrm{SK}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{Carm}_{\mathrm{rap}} &= w_{\mathrm{arm\_sk}} \cdot \mathrm{Cout}_{\mathrm{sk\_rap}} + w_{\mathrm{arm\_mu}} \cdot \mathrm{Cout}_{\mathrm{mu\_rap}} \\[1ex]
\mathrm{Carm}_{\mathrm{free\_rap}} &= \mathrm{fu}_{\mathrm{rap}} \cdot \mathrm{Carm}_{\mathrm{rap}} \\[1ex]
\mathrm{Carm}_{\mathrm{blood\_rap}} &= \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Carm}_{\mathrm{rap}} \\[1ex]
\mathrm{SK}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{SK}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{sk\_rap\_m}} &= \mathrm{SK}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Carm}_{\mathrm{rap\_m}} &= w_{\mathrm{arm\_sk}} \cdot \mathrm{Cout}_{\mathrm{sk\_rap\_m}} + w_{\mathrm{arm\_mu}} \cdot \mathrm{Cout}_{\mathrm{mu\_rap\_m}} \\[1ex]
\mathrm{Carm}_{\mathrm{free\_rap\_m}} &= \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{Carm}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Carm}_{\mathrm{blood\_rap\_m}} &= \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Carm}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Carm}_{\mathrm{blood\_raptot}} &= \mathrm{Carm}_{\mathrm{blood\_rap}} + \mathrm{Carm}_{\mathrm{blood\_rap\_m}} \\[1ex]
\mathrm{Carm}_{\mathrm{raptot}} &= \mathrm{Carm}_{\mathrm{rap}} + \mathrm{Carm}_{\mathrm{rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{ad\_rap}} &= \mathrm{AD}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{AD}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{AD}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{ad\_rap\_m}} &= \mathrm{AD}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{bo\_rap}} &= \mathrm{BO}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{BO}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{BO}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{bo\_rap\_m}} &= \mathrm{BO}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Cout}_{\mathrm{go\_rap}} &= \mathrm{GO}_{\mathrm{\_Cpl\_rap}} \\[1ex]
\mathrm{GO}_{\mathrm{\_Cu\_ti\_rap}} &= \frac{\mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{GO}_{\mathrm{\_Cti\_rap}} \\[1ex]
\mathrm{Cout}_{\mathrm{go\_rap\_m}} &= \mathrm{GO}_{\mathrm{\_Cpl\_rap\_m}} \\[1ex]
\mathrm{Rurine}_{\mathrm{rap\_m}} &= v_{\mathrm{KI\_\_J\_gfr\_rap\_m}}
\end{aligned}
$$

## Reactions

| Rate | Id | Name | Equation | Modifiers |
| --- | --- | --- | --- | --- |
| $v_{\mathrm{J\_iv\_rap}}$ | `J_iv_rap` | intravenous application rap | $\varnothing \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{LU\_\_J\_in\_ve\_pl\_rap}}$ | `LU__J_in_ve_pl_rap` | inflow rap from venous pool | $\mathrm{Cve}_{\mathrm{rap}} \longrightarrow \mathrm{LU}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{LU\_\_J\_out\_pl\_rap}}$ | `LU__J_out_pl_rap` | outflow rap into arterial pool | $\mathrm{LU}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Car}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{LU\_\_J\_ti\_rap}}$ | `LU__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{LU}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{LU}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{LU\_\_J\_in\_ve\_pl\_rap\_m}}$ | `LU__J_in_ve_pl_rap_m` | inflow rap\_m from venous pool | $\mathrm{Cve}_{\mathrm{rap\_m}} \longrightarrow \mathrm{LU}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{LU\_\_J\_out\_pl\_rap\_m}}$ | `LU__J_out_pl_rap_m` | outflow rap\_m into arterial pool | $\mathrm{LU}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Car}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{HE\_\_J\_in\_ar\_pl\_rap}}$ | `HE__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{HE}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{HE\_\_J\_out\_pl\_rap}}$ | `HE__J_out_pl_rap` | outflow rap into venous pool | $\mathrm{HE}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{HE\_\_J\_ti\_rap}}$ | `HE__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{HE}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{HE}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{HE\_\_J\_in\_ar\_pl\_rap\_m}}$ | `HE__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{HE}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{HE\_\_J\_out\_pl\_rap\_m}}$ | `HE__J_out_pl_rap_m` | outflow rap\_m into venous pool | $\mathrm{HE}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cve}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{HE\_\_J\_slow\_rap}}$ | `HE__J_slow_rap` | exchange rap tissue and slow pool | $\mathrm{HE}_{\mathrm{\_Cti\_rap}} \rightleftharpoons \mathrm{HE}_{\mathrm{\_Cslow\_rap}}$ |  |
| $v_{\mathrm{BR\_\_J\_in\_ar\_pl\_rap}}$ | `BR__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{BR}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{BR\_\_J\_out\_pl\_rap}}$ | `BR__J_out_pl_rap` | outflow rap into venous pool | $\mathrm{BR}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{BR\_\_J\_ti\_rap}}$ | `BR__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{BR}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{BR}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{BR\_\_J\_in\_ar\_pl\_rap\_m}}$ | `BR__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{BR}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{BR\_\_J\_out\_pl\_rap\_m}}$ | `BR__J_out_pl_rap_m` | outflow rap\_m into venous pool | $\mathrm{BR}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cve}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{BR\_\_J\_slow\_rap}}$ | `BR__J_slow_rap` | exchange rap tissue and slow pool | $\mathrm{BR}_{\mathrm{\_Cti\_rap}} \rightleftharpoons \mathrm{BR}_{\mathrm{\_Cslow\_rap}}$ |  |
| $v_{\mathrm{LI\_\_J\_in\_ar\_pl\_rap}}$ | `LI__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_rap}}$ | `LI__J_shunt_ar_pl_rap` | shunt rap from arterial pool past the liver into venous pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{LI\_\_J\_in\_po\_pl\_rap}}$ | `LI__J_in_po_pl_rap` | inflow rap from portal pool | $\mathrm{Cpo}_{\mathrm{rap}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_rap}}$ | `LI__J_shunt_po_pl_rap` | shunt rap from portal pool past the liver into venous pool | $\mathrm{Cpo}_{\mathrm{rap}} \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{LI\_\_J\_out\_pl\_rap}}$ | `LI__J_out_pl_rap` | outflow rap into venous pool | $\mathrm{LI}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{LI\_\_J\_ti\_rap}}$ | `LI__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{LI}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{LI}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{LI\_\_J\_in\_ar\_pl\_rap\_m}}$ | `LI__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_rap\_m}}$ | `LI__J_shunt_ar_pl_rap_m` | shunt rap\_m from arterial pool past the liver into venous pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cve}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{LI\_\_J\_in\_po\_pl\_rap\_m}}$ | `LI__J_in_po_pl_rap_m` | inflow rap\_m from portal pool | $\mathrm{Cpo}_{\mathrm{rap\_m}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_rap\_m}}$ | `LI__J_shunt_po_pl_rap_m` | shunt rap\_m from portal pool past the liver into venous pool | $\mathrm{Cpo}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cve}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{LI\_\_J\_out\_pl\_rap\_m}}$ | `LI__J_out_pl_rap_m` | outflow rap\_m into venous pool | $\mathrm{LI}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cve}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{LI\_\_J\_is\_rap\_m}}$ | `LI__J_is_rap_m` | exchange rap\_m plasma and interstitium | $\mathrm{LI}_{\mathrm{\_Cpl\_rap\_m}} \rightleftharpoons \mathrm{LI}_{\mathrm{\_Cis\_rap\_m}}$ |  |
| $v_{\mathrm{LI\_\_J\_ic\_rap\_m}}$ | `LI__J_ic_rap_m` | passive exchange rap\_m interstitium and cells | $\mathrm{LI}_{\mathrm{\_Cis\_rap\_m}} \rightleftharpoons \mathrm{LI}_{\mathrm{\_Cic\_rap\_m}}$ |  |
| $v_{\mathrm{LI\_\_RAP2RX}}$ | `LI__RAP2RX` | rap -&gt; rap\_m (CYP3A4) | $\mathrm{LI}_{\mathrm{\_Cti\_rap}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cic\_rap\_m}}$ |  |
| $v_{\mathrm{LI\_\_RAP2RX5}}$ | `LI__RAP2RX5` | rap -&gt; rap\_m (CYP3A5) | $\mathrm{LI}_{\mathrm{\_Cti\_rap}} \longrightarrow \mathrm{LI}_{\mathrm{\_Cic\_rap\_m}}$ |  |
| $v_{\mathrm{LI\_\_RXBEX}}$ | `LI__RXBEX` | efflux rap\_m apical | $\mathrm{LI}_{\mathrm{\_Cic\_rap\_m}} \longrightarrow \mathrm{Cbile}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{KI\_\_J\_in\_ar\_pl\_rap}}$ | `KI__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{KI}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{KI\_\_J\_out\_pl\_rap}}$ | `KI__J_out_pl_rap` | outflow rap into venous pool | $\mathrm{KI}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{KI\_\_J\_ti\_rap}}$ | `KI__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{KI}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{KI}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{KI\_\_J\_in\_ar\_pl\_rap\_m}}$ | `KI__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{KI}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{KI\_\_J\_out\_pl\_rap\_m}}$ | `KI__J_out_pl_rap_m` | outflow rap\_m into venous pool | $\mathrm{KI}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cve}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{KI\_\_J\_gfr\_rap\_m}}$ | `KI__J_gfr_rap_m` | glomerular filtration rap\_m | $\mathrm{KI}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Aurine}_{\mathrm{rap\_m}}$ | $\mathrm{Car}_{\mathrm{rap\_m}}$ |
| $v_{\mathrm{ST\_\_J\_in\_ar\_pl\_rap}}$ | `ST__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{ST}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{ST\_\_J\_out\_pl\_rap}}$ | `ST__J_out_pl_rap` | outflow rap into portal pool | $\mathrm{ST}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{ST\_\_J\_ti\_rap}}$ | `ST__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{ST}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{ST}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{ST\_\_J\_in\_ar\_pl\_rap\_m}}$ | `ST__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{ST}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{ST\_\_J\_out\_pl\_rap\_m}}$ | `ST__J_out_pl_rap_m` | outflow rap\_m into portal pool | $\mathrm{ST}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_in\_ar\_pl\_rap}}$ | `GU__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_out\_pl\_rap}}$ | `GU__J_out_pl_rap` | outflow rap into portal pool | $\mathrm{GU}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_ti\_rap}}$ | `GU__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{GU}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{GU}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_du\_rap}}$ | `GU__J_mu_blood_du_rap` | mucosal blood rap past the mucosa duodenum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_du\_rap}}$ | `GU__J_mu_in_du_rap` | inflow rap into mucosa duodenum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_du\_rap}}$ | `GU__J_mu_out_du_rap` | outflow rap from mucosa duodenum | $\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_jej1\_rap}}$ | `GU__J_mu_blood_jej1_rap` | mucosal blood rap past the mucosa upper jejunum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_jej1\_rap}}$ | `GU__J_mu_in_jej1_rap` | inflow rap into mucosa upper jejunum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_jej1\_rap}}$ | `GU__J_mu_out_jej1_rap` | outflow rap from mucosa upper jejunum | $\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_jej2\_rap}}$ | `GU__J_mu_blood_jej2_rap` | mucosal blood rap past the mucosa lower jejunum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_jej2\_rap}}$ | `GU__J_mu_in_jej2_rap` | inflow rap into mucosa lower jejunum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_jej2\_rap}}$ | `GU__J_mu_out_jej2_rap` | outflow rap from mucosa lower jejunum | $\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_ile1\_rap}}$ | `GU__J_mu_blood_ile1_rap` | mucosal blood rap past the mucosa upper ileum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_ile1\_rap}}$ | `GU__J_mu_in_ile1_rap` | inflow rap into mucosa upper ileum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_ile1\_rap}}$ | `GU__J_mu_out_ile1_rap` | outflow rap from mucosa upper ileum | $\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_ile2\_rap}}$ | `GU__J_mu_blood_ile2_rap` | mucosal blood rap past the mucosa lower ileum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_ile2\_rap}}$ | `GU__J_mu_in_ile2_rap` | inflow rap into mucosa lower ileum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_ile2\_rap}}$ | `GU__J_mu_out_ile2_rap` | outflow rap from mucosa lower ileum | $\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_cae\_rap}}$ | `GU__J_mu_blood_cae_rap` | mucosal blood rap past the mucosa caecum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_cae\_rap}}$ | `GU__J_mu_in_cae_rap` | inflow rap into mucosa caecum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_cae\_rap}}$ | `GU__J_mu_out_cae_rap` | outflow rap from mucosa caecum | $\mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_asc\_rap}}$ | `GU__J_mu_blood_asc_rap` | mucosal blood rap past the mucosa colon ascendens | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_asc\_rap}}$ | `GU__J_mu_in_asc_rap` | inflow rap into mucosa colon ascendens | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_asc\_rap}}$ | `GU__J_mu_out_asc_rap` | outflow rap from mucosa colon ascendens | $\mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_tra\_rap}}$ | `GU__J_mu_blood_tra_rap` | mucosal blood rap past the mucosa colon transversum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_tra\_rap}}$ | `GU__J_mu_in_tra_rap` | inflow rap into mucosa colon transversum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_tra\_rap}}$ | `GU__J_mu_out_tra_rap` | outflow rap from mucosa colon transversum | $\mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_des\_rap}}$ | `GU__J_mu_blood_des_rap` | mucosal blood rap past the mucosa colon descendens | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_des\_rap}}$ | `GU__J_mu_in_des_rap` | inflow rap into mucosa colon descendens | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_des\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_des\_rap}}$ | `GU__J_mu_out_des_rap` | outflow rap from mucosa colon descendens | $\mathrm{GU}_{\mathrm{\_Cmu\_des\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_sig\_rap}}$ | `GU__J_mu_blood_sig_rap` | mucosal blood rap past the mucosa colon sigmoid | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_sig\_rap}}$ | `GU__J_mu_in_sig_rap` | inflow rap into mucosa colon sigmoid | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_sig\_rap}}$ | `GU__J_mu_out_sig_rap` | outflow rap from mucosa colon sigmoid | $\mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_rec\_rap}}$ | `GU__J_mu_blood_rec_rap` | mucosal blood rap past the mucosa rectum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_rec\_rap}}$ | `GU__J_mu_in_rec_rap` | inflow rap into mucosa rectum | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_rec\_rap}}$ | `GU__J_mu_out_rec_rap` | outflow rap from mucosa rectum | $\mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_st\_rap}}$ | `GU__J_tr_st_rap` | transit rap stomach | $\mathrm{GU}_{\mathrm{\_Clumen\_st\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_du\_rap}}$ | `GU__J_tr_du_rap` | transit rap duodenum | $\mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_du\_rap}}$ | `GU__J_abs_du_rap` | absorption rap duodenum | $\mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_feces\_du\_rap}}$ | `GU__J_feces_du_rap` | unabsorbed fraction rap duodenum into the feces | $\mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_jej1\_rap}}$ | `GU__J_tr_jej1_rap` | transit rap upper jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_jej1\_rap}}$ | `GU__J_abs_jej1_rap` | absorption rap upper jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_feces\_jej1\_rap}}$ | `GU__J_feces_jej1_rap` | unabsorbed fraction rap upper jejunum into the feces | $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_jej2\_rap}}$ | `GU__J_tr_jej2_rap` | transit rap lower jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_jej2\_rap}}$ | `GU__J_abs_jej2_rap` | absorption rap lower jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_feces\_jej2\_rap}}$ | `GU__J_feces_jej2_rap` | unabsorbed fraction rap lower jejunum into the feces | $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_ile1\_rap}}$ | `GU__J_tr_ile1_rap` | transit rap upper ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_ile1\_rap}}$ | `GU__J_abs_ile1_rap` | absorption rap upper ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_feces\_ile1\_rap}}$ | `GU__J_feces_ile1_rap` | unabsorbed fraction rap upper ileum into the feces | $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_ile2\_rap}}$ | `GU__J_tr_ile2_rap` | transit rap lower ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_ile2\_rap}}$ | `GU__J_abs_ile2_rap` | absorption rap lower ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_feces\_ile2\_rap}}$ | `GU__J_feces_ile2_rap` | unabsorbed fraction rap lower ileum into the feces | $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_cae\_rap}}$ | `GU__J_tr_cae_rap` | transit rap caecum | $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_cae\_rap}}$ | `GU__J_abs_cae_rap` | absorption rap caecum | $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_feces\_cae\_rap}}$ | `GU__J_feces_cae_rap` | unabsorbed fraction rap caecum into the feces | $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_asc\_rap}}$ | `GU__J_tr_asc_rap` | transit rap colon ascendens | $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_asc\_rap}}$ | `GU__J_abs_asc_rap` | absorption rap colon ascendens | $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_feces\_asc\_rap}}$ | `GU__J_feces_asc_rap` | unabsorbed fraction rap colon ascendens into the feces | $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_tra\_rap}}$ | `GU__J_tr_tra_rap` | transit rap colon transversum | $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_des\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_tra\_rap}}$ | `GU__J_abs_tra_rap` | absorption rap colon transversum | $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_feces\_tra\_rap}}$ | `GU__J_feces_tra_rap` | unabsorbed fraction rap colon transversum into the feces | $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_des\_rap}}$ | `GU__J_tr_des_rap` | transit rap colon descendens | $\mathrm{GU}_{\mathrm{\_Clumen\_des\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_des\_rap}}$ | `GU__J_abs_des_rap` | absorption rap colon descendens | $\mathrm{GU}_{\mathrm{\_Clumen\_des\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_des\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_feces\_des\_rap}}$ | `GU__J_feces_des_rap` | unabsorbed fraction rap colon descendens into the feces | $\mathrm{GU}_{\mathrm{\_Clumen\_des\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_sig\_rap}}$ | `GU__J_tr_sig_rap` | transit rap colon sigmoid | $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_sig\_rap}}$ | `GU__J_abs_sig_rap` | absorption rap colon sigmoid | $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_feces\_sig\_rap}}$ | `GU__J_feces_sig_rap` | unabsorbed fraction rap colon sigmoid into the feces | $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_rec\_rap}}$ | `GU__J_tr_rec_rap` | transit rap rectum | $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_rec\_rap}}$ | `GU__J_abs_rec_rap` | absorption rap rectum | $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_feces\_rec\_rap}}$ | `GU__J_feces_rec_rap` | unabsorbed fraction rap rectum into the feces | $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_bile\_rap}}$ | `GU__J_bile_rap` | transit rap bile to intestinal lumen | $\mathrm{Cbile}_{\mathrm{rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_po\_rap}}$ | `GU__J_po_rap` | dissolution rap (tablet) stomach | $\varnothing \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_st\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_st\_rap}}$ | `GU__J_trs_st_rap` | transit rap undissolved stomach | $\varnothing \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_du\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_du\_rap}}$ | `GU__J_dis_du_rap` | dissolution rap duodenum | $\mathrm{GU}_{\mathrm{\_Asolid\_du\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_du\_rap}}$ | `GU__J_trs_du_rap` | transit rap undissolved duodenum | $\mathrm{GU}_{\mathrm{\_Asolid\_du\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_jej1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_jej1\_rap}}$ | `GU__J_dis_jej1_rap` | dissolution rap upper jejunum | $\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_jej1\_rap}}$ | `GU__J_trs_jej1_rap` | transit rap undissolved upper jejunum | $\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_jej2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_jej2\_rap}}$ | `GU__J_dis_jej2_rap` | dissolution rap lower jejunum | $\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_jej2\_rap}}$ | `GU__J_trs_jej2_rap` | transit rap undissolved lower jejunum | $\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_ile1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_ile1\_rap}}$ | `GU__J_dis_ile1_rap` | dissolution rap upper ileum | $\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_ile1\_rap}}$ | `GU__J_trs_ile1_rap` | transit rap undissolved upper ileum | $\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_ile2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_ile2\_rap}}$ | `GU__J_dis_ile2_rap` | dissolution rap lower ileum | $\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_ile2\_rap}}$ | `GU__J_trs_ile2_rap` | transit rap undissolved lower ileum | $\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_cae\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_cae\_rap}}$ | `GU__J_dis_cae_rap` | dissolution rap caecum | $\mathrm{GU}_{\mathrm{\_Asolid\_cae\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_cae\_rap}}$ | `GU__J_trs_cae_rap` | transit rap undissolved caecum | $\mathrm{GU}_{\mathrm{\_Asolid\_cae\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_asc\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_asc\_rap}}$ | `GU__J_dis_asc_rap` | dissolution rap colon ascendens | $\mathrm{GU}_{\mathrm{\_Asolid\_asc\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_asc\_rap}}$ | `GU__J_trs_asc_rap` | transit rap undissolved colon ascendens | $\mathrm{GU}_{\mathrm{\_Asolid\_asc\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_tra\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_tra\_rap}}$ | `GU__J_dis_tra_rap` | dissolution rap colon transversum | $\mathrm{GU}_{\mathrm{\_Asolid\_tra\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_tra\_rap}}$ | `GU__J_trs_tra_rap` | transit rap undissolved colon transversum | $\mathrm{GU}_{\mathrm{\_Asolid\_tra\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_des\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_des\_rap}}$ | `GU__J_dis_des_rap` | dissolution rap colon descendens | $\mathrm{GU}_{\mathrm{\_Asolid\_des\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_des\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_des\_rap}}$ | `GU__J_trs_des_rap` | transit rap undissolved colon descendens | $\mathrm{GU}_{\mathrm{\_Asolid\_des\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_sig\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_sig\_rap}}$ | `GU__J_dis_sig_rap` | dissolution rap colon sigmoid | $\mathrm{GU}_{\mathrm{\_Asolid\_sig\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_sig\_rap}}$ | `GU__J_trs_sig_rap` | transit rap undissolved colon sigmoid | $\mathrm{GU}_{\mathrm{\_Asolid\_sig\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Asolid\_rec\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_dis\_rec\_rap}}$ | `GU__J_dis_rec_rap` | dissolution rap rectum | $\mathrm{GU}_{\mathrm{\_Asolid\_rec\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_trs\_rec\_rap}}$ | `GU__J_trs_rec_rap` | transit rap undissolved rectum | $\mathrm{GU}_{\mathrm{\_Asolid\_rec\_rap}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GU\_\_J\_in\_ar\_pl\_rap\_m}}$ | `GU__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_out\_pl\_rap\_m}}$ | `GU__J_out_pl_rap_m` | outflow rap\_m into portal pool | $\mathrm{GU}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_du\_rap\_m}}$ | `GU__J_mu_blood_du_rap_m` | mucosal blood rap\_m past the mucosa duodenum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_du\_rap\_m}}$ | `GU__J_mu_in_du_rap_m` | inflow rap\_m into mucosa duodenum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_du\_rap\_m}}$ | `GU__J_mu_out_du_rap_m` | outflow rap\_m from mucosa duodenum | $\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_jej1\_rap\_m}}$ | `GU__J_mu_blood_jej1_rap_m` | mucosal blood rap\_m past the mucosa upper jejunum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_jej1\_rap\_m}}$ | `GU__J_mu_in_jej1_rap_m` | inflow rap\_m into mucosa upper jejunum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_jej1\_rap\_m}}$ | `GU__J_mu_out_jej1_rap_m` | outflow rap\_m from mucosa upper jejunum | $\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_jej2\_rap\_m}}$ | `GU__J_mu_blood_jej2_rap_m` | mucosal blood rap\_m past the mucosa lower jejunum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_jej2\_rap\_m}}$ | `GU__J_mu_in_jej2_rap_m` | inflow rap\_m into mucosa lower jejunum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_jej2\_rap\_m}}$ | `GU__J_mu_out_jej2_rap_m` | outflow rap\_m from mucosa lower jejunum | $\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_ile1\_rap\_m}}$ | `GU__J_mu_blood_ile1_rap_m` | mucosal blood rap\_m past the mucosa upper ileum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_ile1\_rap\_m}}$ | `GU__J_mu_in_ile1_rap_m` | inflow rap\_m into mucosa upper ileum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_ile1\_rap\_m}}$ | `GU__J_mu_out_ile1_rap_m` | outflow rap\_m from mucosa upper ileum | $\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_ile2\_rap\_m}}$ | `GU__J_mu_blood_ile2_rap_m` | mucosal blood rap\_m past the mucosa lower ileum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_ile2\_rap\_m}}$ | `GU__J_mu_in_ile2_rap_m` | inflow rap\_m into mucosa lower ileum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_ile2\_rap\_m}}$ | `GU__J_mu_out_ile2_rap_m` | outflow rap\_m from mucosa lower ileum | $\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_cae\_rap\_m}}$ | `GU__J_mu_blood_cae_rap_m` | mucosal blood rap\_m past the mucosa caecum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_cae\_rap\_m}}$ | `GU__J_mu_in_cae_rap_m` | inflow rap\_m into mucosa caecum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_cae\_rap\_m}}$ | `GU__J_mu_out_cae_rap_m` | outflow rap\_m from mucosa caecum | $\mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_asc\_rap\_m}}$ | `GU__J_mu_blood_asc_rap_m` | mucosal blood rap\_m past the mucosa colon ascendens | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_asc\_rap\_m}}$ | `GU__J_mu_in_asc_rap_m` | inflow rap\_m into mucosa colon ascendens | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_asc\_rap\_m}}$ | `GU__J_mu_out_asc_rap_m` | outflow rap\_m from mucosa colon ascendens | $\mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_tra\_rap\_m}}$ | `GU__J_mu_blood_tra_rap_m` | mucosal blood rap\_m past the mucosa colon transversum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_tra\_rap\_m}}$ | `GU__J_mu_in_tra_rap_m` | inflow rap\_m into mucosa colon transversum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_tra\_rap\_m}}$ | `GU__J_mu_out_tra_rap_m` | outflow rap\_m from mucosa colon transversum | $\mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_des\_rap\_m}}$ | `GU__J_mu_blood_des_rap_m` | mucosal blood rap\_m past the mucosa colon descendens | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_des\_rap\_m}}$ | `GU__J_mu_in_des_rap_m` | inflow rap\_m into mucosa colon descendens | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_des\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_des\_rap\_m}}$ | `GU__J_mu_out_des_rap_m` | outflow rap\_m from mucosa colon descendens | $\mathrm{GU}_{\mathrm{\_Cmu\_des\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_sig\_rap\_m}}$ | `GU__J_mu_blood_sig_rap_m` | mucosal blood rap\_m past the mucosa colon sigmoid | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_sig\_rap\_m}}$ | `GU__J_mu_in_sig_rap_m` | inflow rap\_m into mucosa colon sigmoid | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_sig\_rap\_m}}$ | `GU__J_mu_out_sig_rap_m` | outflow rap\_m from mucosa colon sigmoid | $\mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_blood\_rec\_rap\_m}}$ | `GU__J_mu_blood_rec_rap_m` | mucosal blood rap\_m past the mucosa rectum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_in\_rec\_rap\_m}}$ | `GU__J_mu_in_rec_rap_m` | inflow rap\_m into mucosa rectum | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_mu\_out\_rec\_rap\_m}}$ | `GU__J_mu_out_rec_rap_m` | outflow rap\_m from mucosa rectum | $\mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_st\_rap\_m}}$ | `GU__J_tr_st_rap_m` | transit rap\_m stomach | $\mathrm{GU}_{\mathrm{\_Clumen\_st\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_du\_rap\_m}}$ | `GU__J_tr_du_rap_m` | transit rap\_m duodenum | $\mathrm{GU}_{\mathrm{\_Clumen\_du\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_du\_rap\_m}}$ | `GU__J_abs_du_rap_m` | absorption rap\_m duodenum | $\mathrm{GU}_{\mathrm{\_Clumen\_du\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_jej1\_rap\_m}}$ | `GU__J_tr_jej1_rap_m` | transit rap\_m upper jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_jej1\_rap\_m}}$ | `GU__J_abs_jej1_rap_m` | absorption rap\_m upper jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_jej2\_rap\_m}}$ | `GU__J_tr_jej2_rap_m` | transit rap\_m lower jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_jej2\_rap\_m}}$ | `GU__J_abs_jej2_rap_m` | absorption rap\_m lower jejunum | $\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_ile1\_rap\_m}}$ | `GU__J_tr_ile1_rap_m` | transit rap\_m upper ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_ile1\_rap\_m}}$ | `GU__J_abs_ile1_rap_m` | absorption rap\_m upper ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_ile2\_rap\_m}}$ | `GU__J_tr_ile2_rap_m` | transit rap\_m lower ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_ile2\_rap\_m}}$ | `GU__J_abs_ile2_rap_m` | absorption rap\_m lower ileum | $\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_cae\_rap\_m}}$ | `GU__J_tr_cae_rap_m` | transit rap\_m caecum | $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_cae\_rap\_m}}$ | `GU__J_abs_cae_rap_m` | absorption rap\_m caecum | $\mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_asc\_rap\_m}}$ | `GU__J_tr_asc_rap_m` | transit rap\_m colon ascendens | $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_asc\_rap\_m}}$ | `GU__J_abs_asc_rap_m` | absorption rap\_m colon ascendens | $\mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_tra\_rap\_m}}$ | `GU__J_tr_tra_rap_m` | transit rap\_m colon transversum | $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_des\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_tra\_rap\_m}}$ | `GU__J_abs_tra_rap_m` | absorption rap\_m colon transversum | $\mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_des\_rap\_m}}$ | `GU__J_tr_des_rap_m` | transit rap\_m colon descendens | $\mathrm{GU}_{\mathrm{\_Clumen\_des\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_des\_rap\_m}}$ | `GU__J_abs_des_rap_m` | absorption rap\_m colon descendens | $\mathrm{GU}_{\mathrm{\_Clumen\_des\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_des\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_sig\_rap\_m}}$ | `GU__J_tr_sig_rap_m` | transit rap\_m colon sigmoid | $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_sig\_rap\_m}}$ | `GU__J_abs_sig_rap_m` | absorption rap\_m colon sigmoid | $\mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_tr\_rec\_rap\_m}}$ | `GU__J_tr_rec_rap_m` | transit rap\_m rectum | $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap\_m}} \longrightarrow \mathrm{Afeces}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_abs\_rec\_rap\_m}}$ | `GU__J_abs_rec_rap_m` | absorption rap\_m rectum | $\mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_J\_bile\_rap\_m}}$ | `GU__J_bile_rap_m` | transit rap\_m bile to intestinal lumen | $\mathrm{Cbile}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RAP2RXGU\_du}}$ | `GU__RAP2RXGU_du` | rap -&gt; rap\_m mucosa duodenum (CYP3A4) | $\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RAP2RXGU\_jej1}}$ | `GU__RAP2RXGU_jej1` | rap -&gt; rap\_m mucosa upper jejunum (CYP3A4) | $\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RAP2RXGU\_jej2}}$ | `GU__RAP2RXGU_jej2` | rap -&gt; rap\_m mucosa lower jejunum (CYP3A4) | $\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RAP2RXGU\_ile1}}$ | `GU__RAP2RXGU_ile1` | rap -&gt; rap\_m mucosa upper ileum (CYP3A4) | $\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RAP2RXGU\_ile2}}$ | `GU__RAP2RXGU_ile2` | rap -&gt; rap\_m mucosa lower ileum (CYP3A4) | $\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RAP2RX5GU\_du}}$ | `GU__RAP2RX5GU_du` | rap -&gt; rap\_m mucosa duodenum (CYP3A5) | $\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RAP2RX5GU\_jej1}}$ | `GU__RAP2RX5GU_jej1` | rap -&gt; rap\_m mucosa upper jejunum (CYP3A5) | $\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RAP2RX5GU\_jej2}}$ | `GU__RAP2RX5GU_jej2` | rap -&gt; rap\_m mucosa lower jejunum (CYP3A5) | $\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RAP2RX5GU\_ile1}}$ | `GU__RAP2RX5GU_ile1` | rap -&gt; rap\_m mucosa upper ileum (CYP3A5) | $\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RAP2RX5GU\_ile2}}$ | `GU__RAP2RX5GU_ile2` | rap -&gt; rap\_m mucosa lower ileum (CYP3A5) | $\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RAPPG\_du}}$ | `GU__RAPPG_du` | efflux rap apical mucosa duodenum (ABCB1) | $\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}}$ |  |
| $v_{\mathrm{GU\_\_RAPPG\_jej1}}$ | `GU__RAPPG_jej1` | efflux rap apical mucosa upper jejunum (ABCB1) | $\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_RAPPG\_jej2}}$ | `GU__RAPPG_jej2` | efflux rap apical mucosa lower jejunum (ABCB1) | $\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_RAPPG\_ile1}}$ | `GU__RAPPG_ile1` | efflux rap apical mucosa upper ileum (ABCB1) | $\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}}$ |  |
| $v_{\mathrm{GU\_\_RAPPG\_ile2}}$ | `GU__RAPPG_ile2` | efflux rap apical mucosa lower ileum (ABCB1) | $\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}}$ |  |
| $v_{\mathrm{GU\_\_RXEFF\_du}}$ | `GU__RXEFF_du` | efflux rap\_m apical mucosa duodenum | $\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RXEFF\_jej1}}$ | `GU__RXEFF_jej1` | efflux rap\_m apical mucosa upper jejunum | $\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RXEFF\_jej2}}$ | `GU__RXEFF_jej2` | efflux rap\_m apical mucosa lower jejunum | $\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RXEFF\_ile1}}$ | `GU__RXEFF_ile1` | efflux rap\_m apical mucosa upper ileum | $\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap\_m}}$ |  |
| $v_{\mathrm{GU\_\_RXEFF\_ile2}}$ | `GU__RXEFF_ile2` | efflux rap\_m apical mucosa lower ileum | $\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}} \longrightarrow \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap\_m}}$ |  |
| $v_{\mathrm{SP\_\_J\_in\_ar\_pl\_rap}}$ | `SP__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{SP}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{SP\_\_J\_out\_pl\_rap}}$ | `SP__J_out_pl_rap` | outflow rap into portal pool | $\mathrm{SP}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{SP\_\_J\_ti\_rap}}$ | `SP__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{SP}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{SP}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{SP\_\_J\_in\_ar\_pl\_rap\_m}}$ | `SP__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{SP}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{SP\_\_J\_out\_pl\_rap\_m}}$ | `SP__J_out_pl_rap_m` | outflow rap\_m into portal pool | $\mathrm{SP}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{PA\_\_J\_in\_ar\_pl\_rap}}$ | `PA__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{PA}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{PA\_\_J\_out\_pl\_rap}}$ | `PA__J_out_pl_rap` | outflow rap into portal pool | $\mathrm{PA}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{PA\_\_J\_ti\_rap}}$ | `PA__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{PA}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{PA}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{PA\_\_J\_in\_ar\_pl\_rap\_m}}$ | `PA__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{PA}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{PA\_\_J\_out\_pl\_rap\_m}}$ | `PA__J_out_pl_rap_m` | outflow rap\_m into portal pool | $\mathrm{PA}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cpo}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{MU\_\_J\_in\_ar\_pl\_rap}}$ | `MU__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{MU}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{MU\_\_J\_out\_pl\_rap}}$ | `MU__J_out_pl_rap` | outflow rap into venous pool | $\mathrm{MU}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{MU\_\_J\_ti\_rap}}$ | `MU__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{MU}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{MU}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{MU\_\_J\_in\_ar\_pl\_rap\_m}}$ | `MU__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{MU}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{MU\_\_J\_out\_pl\_rap\_m}}$ | `MU__J_out_pl_rap_m` | outflow rap\_m into venous pool | $\mathrm{MU}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cve}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{MU\_\_J\_slow\_rap}}$ | `MU__J_slow_rap` | exchange rap tissue and slow pool | $\mathrm{MU}_{\mathrm{\_Cti\_rap}} \rightleftharpoons \mathrm{MU}_{\mathrm{\_Cslow\_rap}}$ |  |
| $v_{\mathrm{SK\_\_J\_in\_ar\_pl\_rap}}$ | `SK__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{SK}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{SK\_\_J\_out\_pl\_rap}}$ | `SK__J_out_pl_rap` | outflow rap into venous pool | $\mathrm{SK}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{SK\_\_J\_ti\_rap}}$ | `SK__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{SK}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{SK}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{SK\_\_J\_in\_ar\_pl\_rap\_m}}$ | `SK__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{SK}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{SK\_\_J\_out\_pl\_rap\_m}}$ | `SK__J_out_pl_rap_m` | outflow rap\_m into venous pool | $\mathrm{SK}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cve}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{SK\_\_J\_slow\_rap}}$ | `SK__J_slow_rap` | exchange rap tissue and slow pool | $\mathrm{SK}_{\mathrm{\_Cti\_rap}} \rightleftharpoons \mathrm{SK}_{\mathrm{\_Cslow\_rap}}$ |  |
| $v_{\mathrm{AD\_\_J\_in\_ar\_pl\_rap}}$ | `AD__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{AD}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{AD\_\_J\_out\_pl\_rap}}$ | `AD__J_out_pl_rap` | outflow rap into venous pool | $\mathrm{AD}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{AD\_\_J\_ti\_rap}}$ | `AD__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{AD}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{AD}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{AD\_\_J\_in\_ar\_pl\_rap\_m}}$ | `AD__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{AD}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{AD\_\_J\_out\_pl\_rap\_m}}$ | `AD__J_out_pl_rap_m` | outflow rap\_m into venous pool | $\mathrm{AD}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cve}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{AD\_\_J\_slow\_rap}}$ | `AD__J_slow_rap` | exchange rap tissue and slow pool | $\mathrm{AD}_{\mathrm{\_Cti\_rap}} \rightleftharpoons \mathrm{AD}_{\mathrm{\_Cslow\_rap}}$ |  |
| $v_{\mathrm{BO\_\_J\_in\_ar\_pl\_rap}}$ | `BO__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{BO}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{BO\_\_J\_out\_pl\_rap}}$ | `BO__J_out_pl_rap` | outflow rap into venous pool | $\mathrm{BO}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{BO\_\_J\_ti\_rap}}$ | `BO__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{BO}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{BO}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{BO\_\_J\_in\_ar\_pl\_rap\_m}}$ | `BO__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{BO}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{BO\_\_J\_out\_pl\_rap\_m}}$ | `BO__J_out_pl_rap_m` | outflow rap\_m into venous pool | $\mathrm{BO}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cve}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{BO\_\_J\_slow\_rap}}$ | `BO__J_slow_rap` | exchange rap tissue and slow pool | $\mathrm{BO}_{\mathrm{\_Cti\_rap}} \rightleftharpoons \mathrm{BO}_{\mathrm{\_Cslow\_rap}}$ |  |
| $v_{\mathrm{GO\_\_J\_in\_ar\_pl\_rap}}$ | `GO__J_in_ar_pl_rap` | inflow rap from arterial pool | $\mathrm{Car}_{\mathrm{rap}} \longrightarrow \mathrm{GO}_{\mathrm{\_Cpl\_rap}}$ |  |
| $v_{\mathrm{GO\_\_J\_out\_pl\_rap}}$ | `GO__J_out_pl_rap` | outflow rap into venous pool | $\mathrm{GO}_{\mathrm{\_Cpl\_rap}} \longrightarrow \mathrm{Cve}_{\mathrm{rap}}$ |  |
| $v_{\mathrm{GO\_\_J\_ti\_rap}}$ | `GO__J_ti_rap` | exchange rap plasma and tissue | $\mathrm{GO}_{\mathrm{\_Cpl\_rap}} \rightleftharpoons \mathrm{GO}_{\mathrm{\_Cti\_rap}}$ |  |
| $v_{\mathrm{GO\_\_J\_in\_ar\_pl\_rap\_m}}$ | `GO__J_in_ar_pl_rap_m` | inflow rap\_m from arterial pool | $\mathrm{Car}_{\mathrm{rap\_m}} \longrightarrow \mathrm{GO}_{\mathrm{\_Cpl\_rap\_m}}$ |  |
| $v_{\mathrm{GO\_\_J\_out\_pl\_rap\_m}}$ | `GO__J_out_pl_rap_m` | outflow rap\_m into venous pool | $\mathrm{GO}_{\mathrm{\_Cpl\_rap\_m}} \longrightarrow \mathrm{Cve}_{\mathrm{rap\_m}}$ |  |
| $v_{\mathrm{GO\_\_J\_slow\_rap}}$ | `GO__J_slow_rap` | exchange rap tissue and slow pool | $\mathrm{GO}_{\mathrm{\_Cti\_rap}} \rightleftharpoons \mathrm{GO}_{\mathrm{\_Cslow\_rap}}$ |  |

The rates of the reactions are:

$$
\begin{aligned}
v_{\mathrm{J\_iv\_rap}} &= \frac{\mathrm{Kiv}_{\mathrm{rap}} \cdot \mathrm{IVDOSE}_{\mathrm{rap}}}{\mathrm{Mr}_{\mathrm{rap}}} \\[1ex]
v_{\mathrm{LU\_\_J\_in\_ve\_pl\_rap}} &= \mathrm{Qlu} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cve}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{LU\_\_J\_out\_pl\_rap}} &= \mathrm{Qlu} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{lu\_rap}} \\[1ex]
v_{\mathrm{LU\_\_J\_ti\_rap}} &= \mathrm{LU}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{LU}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{LU}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{LU\_\_J\_in\_ve\_pl\_rap\_m}} &= \mathrm{Qlu} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cve}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{LU\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qlu} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{lu\_rap\_m}} \\[1ex]
v_{\mathrm{HE\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{Qhe} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{HE\_\_J\_out\_pl\_rap}} &= \mathrm{Qhe} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{he\_rap}} \\[1ex]
v_{\mathrm{HE\_\_J\_ti\_rap}} &= \mathrm{HE}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{HE}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{HE}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{HE\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{Qhe} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{HE\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qhe} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{he\_rap\_m}} \\[1ex]
v_{\mathrm{HE\_\_J\_slow\_rap}} &= \mathrm{kslow}_{\mathrm{rap}} \cdot \mathrm{HE}_{\mathrm{\_Vti}} \cdot \mathopen{}\left(\mathrm{Kpslow}_{\mathrm{rap}} \cdot \mathrm{HE}_{\mathrm{\_Cti\_rap}} - \mathrm{HE}_{\mathrm{\_Cslow\_rap}}\right) \\[1ex]
v_{\mathrm{BR\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{Qbr} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{BR\_\_J\_out\_pl\_rap}} &= \mathrm{Qbr} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{br\_rap}} \\[1ex]
v_{\mathrm{BR\_\_J\_ti\_rap}} &= \mathrm{BR}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{BR}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{BR}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{BR\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{Qbr} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{BR\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qbr} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{br\_rap\_m}} \\[1ex]
v_{\mathrm{BR\_\_J\_slow\_rap}} &= \mathrm{kslow}_{\mathrm{rap}} \cdot \mathrm{BR}_{\mathrm{\_Vti}} \cdot \mathopen{}\left(\mathrm{Kpslow}_{\mathrm{rap}} \cdot \mathrm{BR}_{\mathrm{\_Cti\_rap}} - \mathrm{BR}_{\mathrm{\_Cslow\_rap}}\right) \\[1ex]
v_{\mathrm{LI\_\_J\_in\_ar\_pl\_rap}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qha} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_rap}} &= f_{\mathrm{shunt}} \cdot \mathrm{Qha} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{LI\_\_J\_in\_po\_pl\_rap}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qpo} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cpo}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_rap}} &= f_{\mathrm{shunt}} \cdot \mathrm{Qpo} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cpo}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{LI\_\_J\_out\_pl\_rap}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qh} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{li\_rap}} \\[1ex]
v_{\mathrm{LI\_\_J\_ti\_rap}} &= \mathrm{LI}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{LI}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{LI}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{LI\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qha} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_rap\_m}} &= f_{\mathrm{shunt}} \cdot \mathrm{Qha} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{LI\_\_J\_in\_po\_pl\_rap\_m}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qpo} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cpo}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_rap\_m}} &= f_{\mathrm{shunt}} \cdot \mathrm{Qpo} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cpo}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{LI\_\_J\_out\_pl\_rap\_m}} &= \mathopen{}\left(1 - f_{\mathrm{shunt}}\right) \cdot \mathrm{Qh} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{li\_rap\_m}} \\[1ex]
v_{\mathrm{LI\_\_J\_is\_rap\_m}} &= \mathrm{LI}_{\mathrm{\_PS\_vas}} \cdot \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathopen{}\left(\mathrm{LI}_{\mathrm{\_Cpl\_rap\_m}} - \frac{\mathrm{LI}_{\mathrm{\_Cis\_rap\_m}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_rap\_m}}}\right) \\[1ex]
v_{\mathrm{LI\_\_J\_ic\_rap\_m}} &= \mathrm{LI}_{\mathrm{\_PS\_rap\_m}} \cdot \mathopen{}\left(\frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{LI}_{\mathrm{\_K\_int\_pls\_rap\_m}}} \cdot \mathrm{LI}_{\mathrm{\_Cis\_rap\_m}} - \frac{\mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_rap\_m}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_rap\_m}}\right) \\[1ex]
v_{\mathrm{LI\_\_RAP2RX}} &= \frac{\mathrm{LI}_{\mathrm{\_f\_cyp3a4}} \cdot \mathrm{fimp}_{\mathrm{li\_cyp3a4}} \cdot f_{\mathrm{functional}} \cdot \mathrm{LI}_{\mathrm{\_RAP2RX\_k}} \cdot \mathrm{Vli} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{LI}_{\mathrm{\_Cti\_rap}} \\[1ex]
v_{\mathrm{LI\_\_RAP2RX5}} &= \frac{\mathrm{LI}_{\mathrm{\_f\_cyp3a5}} \cdot \mathrm{fimp}_{\mathrm{li\_cyp3a5}} \cdot f_{\mathrm{functional}} \cdot \mathrm{LI}_{\mathrm{\_RAP2RX5\_k}} \cdot \mathrm{Vli} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{Kp}_{\mathrm{rap}}} \cdot \mathrm{LI}_{\mathrm{\_Cti\_rap}} \\[1ex]
v_{\mathrm{LI\_\_RXBEX}} &= \frac{f_{\mathrm{functional}} \cdot \mathrm{LI}_{\mathrm{\_RXBEX\_k}} \cdot \mathrm{Vli} \cdot \mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{LI}_{\mathrm{\_K\_cell\_pls\_rap\_m}}} \cdot \mathrm{LI}_{\mathrm{\_Cic\_rap\_m}} \\[1ex]
v_{\mathrm{KI\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{Qki} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{KI\_\_J\_out\_pl\_rap}} &= \mathrm{Qki} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{ki\_rap}} \\[1ex]
v_{\mathrm{KI\_\_J\_ti\_rap}} &= \mathrm{KI}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{KI}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{KI}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{KI\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{Qki} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{KI\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qki} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{ki\_rap\_m}} - \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GFR} \cdot \mathrm{Cout}_{\mathrm{ki\_rap\_m}} \cdot \mathopen{}\left(1 - f_{\mathrm{reabsorbed\_rap\_m}}\right) \\[1ex]
v_{\mathrm{KI\_\_J\_gfr\_rap\_m}} &= \mathrm{fu}_{\mathrm{rap\_m}} \cdot \mathrm{GFR} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \cdot \mathopen{}\left(1 - f_{\mathrm{reabsorbed\_rap\_m}}\right) \\[1ex]
v_{\mathrm{ST\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{Qst} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{ST\_\_J\_out\_pl\_rap}} &= \mathrm{Qst} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{st\_rap}} \\[1ex]
v_{\mathrm{ST\_\_J\_ti\_rap}} &= \mathrm{ST}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{ST}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{ST}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{ST\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{Qst} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{ST\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qst} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{st\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgu\_wall}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_out\_pl\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgu\_wall}} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{si\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_ti\_rap}} &= \mathrm{GU}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{GU}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_du\_rap}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_du}} \cdot \mathrm{BP}_{\mathrm{rap}} - \mathrm{GU}_{\mathrm{\_Qgut\_du\_rap}}\right) \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_du\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgut\_du\_rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_du\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_du\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_jej1\_rap}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_jej1}} \cdot \mathrm{BP}_{\mathrm{rap}} - \mathrm{GU}_{\mathrm{\_Qgut\_jej1\_rap}}\right) \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_jej1\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgut\_jej1\_rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_jej1\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_jej1\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_jej2\_rap}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_jej2}} \cdot \mathrm{BP}_{\mathrm{rap}} - \mathrm{GU}_{\mathrm{\_Qgut\_jej2\_rap}}\right) \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_jej2\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgut\_jej2\_rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_jej2\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_jej2\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_ile1\_rap}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_ile1}} \cdot \mathrm{BP}_{\mathrm{rap}} - \mathrm{GU}_{\mathrm{\_Qgut\_ile1\_rap}}\right) \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_ile1\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgut\_ile1\_rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_ile1\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_ile1\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_ile2\_rap}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_ile2}} \cdot \mathrm{BP}_{\mathrm{rap}} - \mathrm{GU}_{\mathrm{\_Qgut\_ile2\_rap}}\right) \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_ile2\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgut\_ile2\_rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_ile2\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_ile2\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_cae\_rap}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_cae}} \cdot \mathrm{BP}_{\mathrm{rap}} - \mathrm{GU}_{\mathrm{\_Qgut\_cae\_rap}}\right) \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_cae\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgut\_cae\_rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_cae\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_cae\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_asc\_rap}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_asc}} \cdot \mathrm{BP}_{\mathrm{rap}} - \mathrm{GU}_{\mathrm{\_Qgut\_asc\_rap}}\right) \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_asc\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgut\_asc\_rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_asc\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_asc\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_tra\_rap}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_tra}} \cdot \mathrm{BP}_{\mathrm{rap}} - \mathrm{GU}_{\mathrm{\_Qgut\_tra\_rap}}\right) \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_tra\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgut\_tra\_rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_tra\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_tra\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_des\_rap}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_des}} \cdot \mathrm{BP}_{\mathrm{rap}} - \mathrm{GU}_{\mathrm{\_Qgut\_des\_rap}}\right) \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_des\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgut\_des\_rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_des\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_des\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_des\_rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_sig\_rap}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_sig}} \cdot \mathrm{BP}_{\mathrm{rap}} - \mathrm{GU}_{\mathrm{\_Qgut\_sig\_rap}}\right) \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_sig\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgut\_sig\_rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_sig\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_sig\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_rec\_rap}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_rec}} \cdot \mathrm{BP}_{\mathrm{rap}} - \mathrm{GU}_{\mathrm{\_Qgut\_rec\_rap}}\right) \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_rec\_rap}} &= \mathrm{GU}_{\mathrm{\_Qgut\_rec\_rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_rec\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_rec\_rap}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_st\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_st}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_st\_rap}}}{\mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st}} + \mathrm{FED} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st\_fed}} - \mathrm{GU}_{\mathrm{\_T\_st}}\right)\right) \cdot \mathrm{fimp}_{\mathrm{t\_stomach}}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_du\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_du}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_du}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_du\_rap}} &= \frac{\mathrm{fabs}_{\mathrm{rap}} \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_du}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_du}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_feces\_du\_rap}} &= \frac{\mathopen{}\left(1 - \mathrm{fabs}_{\mathrm{rap}}\right) \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_du}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_du}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_jej1\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_jej1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_jej1\_rap}} &= \frac{\mathrm{fabs}_{\mathrm{rap}} \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_feces\_jej1\_rap}} &= \frac{\mathopen{}\left(1 - \mathrm{fabs}_{\mathrm{rap}}\right) \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_jej2\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_jej2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_jej2\_rap}} &= \frac{\mathrm{fabs}_{\mathrm{rap}} \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_feces\_jej2\_rap}} &= \frac{\mathopen{}\left(1 - \mathrm{fabs}_{\mathrm{rap}}\right) \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_ile1\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_ile1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_ile1\_rap}} &= \frac{\mathrm{fabs}_{\mathrm{rap}} \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_feces\_ile1\_rap}} &= \frac{\mathopen{}\left(1 - \mathrm{fabs}_{\mathrm{rap}}\right) \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_ile2\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_ile2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_ile2\_rap}} &= \frac{\mathrm{fabs}_{\mathrm{rap}} \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_feces\_ile2\_rap}} &= \frac{\mathopen{}\left(1 - \mathrm{fabs}_{\mathrm{rap}}\right) \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_cae\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_cae}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_cae\_rap}} &= \frac{\mathrm{fabs}_{\mathrm{rap}} \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_feces\_cae\_rap}} &= \frac{\mathopen{}\left(1 - \mathrm{fabs}_{\mathrm{rap}}\right) \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_asc\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_asc}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_asc\_rap}} &= \frac{\mathrm{fabs}_{\mathrm{rap}} \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_feces\_asc\_rap}} &= \frac{\mathopen{}\left(1 - \mathrm{fabs}_{\mathrm{rap}}\right) \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_tra\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_tra}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_tra\_rap}} &= \frac{\mathrm{fabs}_{\mathrm{rap}} \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_feces\_tra\_rap}} &= \frac{\mathopen{}\left(1 - \mathrm{fabs}_{\mathrm{rap}}\right) \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_des\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_des}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_des\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_des}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_des\_rap}} &= \frac{\mathrm{fabs}_{\mathrm{rap}} \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_des}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_des}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_des\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_feces\_des\_rap}} &= \frac{\mathopen{}\left(1 - \mathrm{fabs}_{\mathrm{rap}}\right) \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_des}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_des}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_des\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_sig\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_sig}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_sig\_rap}} &= \frac{\mathrm{fabs}_{\mathrm{rap}} \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_feces\_sig\_rap}} &= \frac{\mathopen{}\left(1 - \mathrm{fabs}_{\mathrm{rap}}\right) \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_rec\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_rec}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_rec\_rap}} &= \frac{\mathrm{fabs}_{\mathrm{rap}} \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_feces\_rec\_rap}} &= \frac{\mathopen{}\left(1 - \mathrm{fabs}_{\mathrm{rap}}\right) \cdot \mathrm{ka}_{\mathrm{rap}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_bile\_rap}} &= k_{\mathrm{bile}} \cdot \mathrm{Vbile} \cdot \mathrm{Cbile}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_po\_rap}} &= \frac{\frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{PODOSE}_{\mathrm{rap}}}{\mathrm{Mr}_{\mathrm{rap}}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_st\_rap}} &= \frac{\frac{\mathrm{PODOSE}_{\mathrm{rap}}}{\mathrm{Mr}_{\mathrm{rap}}}}{\mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st}} + \mathrm{FED} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st\_fed}} - \mathrm{GU}_{\mathrm{\_T\_st}}\right)\right) \cdot \mathrm{fimp}_{\mathrm{t\_stomach}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_du\_rap}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{GU}_{\mathrm{\_Asolid\_du\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_du\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_du\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_du}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_jej1\_rap}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{GU}_{\mathrm{\_Asolid\_jej1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_jej1\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_jej1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_jej2\_rap}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{GU}_{\mathrm{\_Asolid\_jej2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_jej2\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_jej2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_ile1\_rap}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{GU}_{\mathrm{\_Asolid\_ile1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_ile1\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_ile1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_ile2\_rap}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{GU}_{\mathrm{\_Asolid\_ile2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_ile2\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_ile2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_cae\_rap}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{GU}_{\mathrm{\_Asolid\_cae\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_cae\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_cae\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_cae}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_asc\_rap}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{GU}_{\mathrm{\_Asolid\_asc\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_asc\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_asc\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_asc}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_tra\_rap}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{GU}_{\mathrm{\_Asolid\_tra\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_tra\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_tra\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_tra}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_des\_rap}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{GU}_{\mathrm{\_Asolid\_des\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_des\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_des\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_des}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_sig\_rap}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{GU}_{\mathrm{\_Asolid\_sig\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_sig\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_sig\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_sig}}} \\[1ex]
v_{\mathrm{GU\_\_J\_dis\_rec\_rap}} &= \frac{\mathrm{Ka}_{\mathrm{dis\_rap}}}{60} \cdot \mathopen{}\left(1 + \mathrm{FED} \cdot \mathopen{}\left(f_{\mathrm{dis\_fed\_rap}} - 1\right)\right) \cdot \mathrm{GU}_{\mathrm{\_Asolid\_rec\_rap}} \\[1ex]
v_{\mathrm{GU\_\_J\_trs\_rec\_rap}} &= \frac{\mathrm{GU}_{\mathrm{\_Asolid\_rec\_rap}}}{\mathrm{GU}_{\mathrm{\_T\_rec}}} \\[1ex]
v_{\mathrm{GU\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgu\_wall}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_out\_pl\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgu\_wall}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{si\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_du\_rap\_m}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_du}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} - \mathrm{GU}_{\mathrm{\_Qgut\_du\_rap\_m}}\right) \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_du\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgut\_du\_rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_du\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_du\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_jej1\_rap\_m}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_jej1}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} - \mathrm{GU}_{\mathrm{\_Qgut\_jej1\_rap\_m}}\right) \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_jej1\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgut\_jej1\_rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_jej1\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_jej1\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_jej2\_rap\_m}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_jej2}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} - \mathrm{GU}_{\mathrm{\_Qgut\_jej2\_rap\_m}}\right) \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_jej2\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgut\_jej2\_rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_jej2\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_jej2\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_ile1\_rap\_m}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_ile1}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} - \mathrm{GU}_{\mathrm{\_Qgut\_ile1\_rap\_m}}\right) \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_ile1\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgut\_ile1\_rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_ile1\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_ile1\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_ile2\_rap\_m}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_ile2}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} - \mathrm{GU}_{\mathrm{\_Qgut\_ile2\_rap\_m}}\right) \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_ile2\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgut\_ile2\_rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_ile2\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_ile2\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_cae\_rap\_m}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_cae}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} - \mathrm{GU}_{\mathrm{\_Qgut\_cae\_rap\_m}}\right) \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_cae\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgut\_cae\_rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_cae\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_cae\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_asc\_rap\_m}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_asc}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} - \mathrm{GU}_{\mathrm{\_Qgut\_asc\_rap\_m}}\right) \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_asc\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgut\_asc\_rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_asc\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_asc\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_tra\_rap\_m}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_tra}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} - \mathrm{GU}_{\mathrm{\_Qgut\_tra\_rap\_m}}\right) \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_tra\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgut\_tra\_rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_tra\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_tra\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_des\_rap\_m}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_des}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} - \mathrm{GU}_{\mathrm{\_Qgut\_des\_rap\_m}}\right) \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_des\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgut\_des\_rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_des\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_des\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_des\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_sig\_rap\_m}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_sig}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} - \mathrm{GU}_{\mathrm{\_Qgut\_sig\_rap\_m}}\right) \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_sig\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgut\_sig\_rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_sig\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_sig\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_blood\_rec\_rap\_m}} &= \mathopen{}\left(\mathrm{GU}_{\mathrm{\_Qmu\_rec}} \cdot \mathrm{BP}_{\mathrm{rap\_m}} - \mathrm{GU}_{\mathrm{\_Qgut\_rec\_rap\_m}}\right) \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_in\_rec\_rap\_m}} &= \mathrm{GU}_{\mathrm{\_Qgut\_rec\_rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_mu\_out\_rec\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Qgut\_rec\_rap\_m}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_st\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_st}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_st\_rap\_m}}}{\mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st}} + \mathrm{FED} \cdot \mathopen{}\left(\mathrm{GU}_{\mathrm{\_T\_st\_fed}} - \mathrm{GU}_{\mathrm{\_T\_st}}\right)\right) \cdot \mathrm{fimp}_{\mathrm{t\_stomach}}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_du\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_du}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_T\_du}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_du\_rap\_m}} &= \frac{\mathrm{ka}_{\mathrm{rap\_m}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_du}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_du}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_du\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_jej1\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_T\_jej1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_jej1\_rap\_m}} &= \frac{\mathrm{ka}_{\mathrm{rap\_m}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_jej2\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_T\_jej2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_jej2\_rap\_m}} &= \frac{\mathrm{ka}_{\mathrm{rap\_m}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_ile1\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_T\_ile1}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_ile1\_rap\_m}} &= \frac{\mathrm{ka}_{\mathrm{rap\_m}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_ile2\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_T\_ile2}} \cdot \mathrm{fimp}_{\mathrm{t\_si}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_ile2\_rap\_m}} &= \frac{\mathrm{ka}_{\mathrm{rap\_m}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_cae\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_T\_cae}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_cae\_rap\_m}} &= \frac{\mathrm{ka}_{\mathrm{rap\_m}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_cae}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_asc\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_T\_asc}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_asc\_rap\_m}} &= \frac{\mathrm{ka}_{\mathrm{rap\_m}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_asc}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_tra\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_T\_tra}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_tra\_rap\_m}} &= \frac{\mathrm{ka}_{\mathrm{rap\_m}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_tra}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_des\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_des}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_des\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_T\_des}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_des\_rap\_m}} &= \frac{\mathrm{ka}_{\mathrm{rap\_m}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_des}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_des}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_des\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_sig\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_T\_sig}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_sig\_rap\_m}} &= \frac{\mathrm{ka}_{\mathrm{rap\_m}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_sig}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_tr\_rec\_rap\_m}} &= \frac{\mathrm{GU}_{\mathrm{\_Vlumen\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_T\_rec}}} \\[1ex]
v_{\mathrm{GU\_\_J\_abs\_rec\_rap\_m}} &= \frac{\mathrm{ka}_{\mathrm{rap\_m}}}{60} \cdot \mathrm{GU}_{\mathrm{\_f\_area\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Vlumen\_rec}} \cdot \mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_J\_bile\_rap\_m}} &= k_{\mathrm{bile}} \cdot \mathrm{Vbile} \cdot \mathrm{Cbile}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_RAP2RXGU\_du}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_cyp3a4}} \cdot \mathrm{fimp}_{\mathrm{si\_cyp3a4}} \cdot \mathrm{GU}_{\mathrm{\_w\_cyp3a4\_du}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RXGU\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAP2RXGU\_jej1}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_cyp3a4}} \cdot \mathrm{fimp}_{\mathrm{si\_cyp3a4}} \cdot \mathrm{GU}_{\mathrm{\_w\_cyp3a4\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RXGU\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAP2RXGU\_jej2}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_cyp3a4}} \cdot \mathrm{fimp}_{\mathrm{si\_cyp3a4}} \cdot \mathrm{GU}_{\mathrm{\_w\_cyp3a4\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RXGU\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAP2RXGU\_ile1}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_cyp3a4}} \cdot \mathrm{fimp}_{\mathrm{si\_cyp3a4}} \cdot \mathrm{GU}_{\mathrm{\_w\_cyp3a4\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RXGU\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAP2RXGU\_ile2}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_cyp3a4}} \cdot \mathrm{fimp}_{\mathrm{si\_cyp3a4}} \cdot \mathrm{GU}_{\mathrm{\_w\_cyp3a4\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RXGU\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAP2RX5GU\_du}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_cyp3a5}} \cdot \mathrm{GU}_{\mathrm{\_w\_uniform\_du}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RX5GU\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAP2RX5GU\_jej1}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_cyp3a5}} \cdot \mathrm{GU}_{\mathrm{\_w\_uniform\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RX5GU\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAP2RX5GU\_jej2}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_cyp3a5}} \cdot \mathrm{GU}_{\mathrm{\_w\_uniform\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RX5GU\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAP2RX5GU\_ile1}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_cyp3a5}} \cdot \mathrm{GU}_{\mathrm{\_w\_uniform\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RX5GU\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAP2RX5GU\_ile2}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_cyp3a5}} \cdot \mathrm{GU}_{\mathrm{\_w\_uniform\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_RAP2RX5GU\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAPPG\_du}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_abcb1}} \cdot \mathrm{GU}_{\mathrm{\_w\_uniform\_du}} \cdot \mathrm{GU}_{\mathrm{\_RAPPG\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAPPG\_jej1}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_abcb1}} \cdot \mathrm{GU}_{\mathrm{\_w\_uniform\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_RAPPG\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAPPG\_jej2}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_abcb1}} \cdot \mathrm{GU}_{\mathrm{\_w\_uniform\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_RAPPG\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAPPG\_ile1}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_abcb1}} \cdot \mathrm{GU}_{\mathrm{\_w\_uniform\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_RAPPG\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RAPPG\_ile2}} &= \frac{\mathrm{GU}_{\mathrm{\_f\_abcb1}} \cdot \mathrm{GU}_{\mathrm{\_w\_uniform\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_RAPPG\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}} \\[1ex]
v_{\mathrm{GU\_\_RXEFF\_du}} &= \frac{\mathrm{GU}_{\mathrm{\_w\_uniform\_du}} \cdot \mathrm{GU}_{\mathrm{\_RXEFF\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_RXEFF\_jej1}} &= \frac{\mathrm{GU}_{\mathrm{\_w\_uniform\_jej1}} \cdot \mathrm{GU}_{\mathrm{\_RXEFF\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_RXEFF\_jej2}} &= \frac{\mathrm{GU}_{\mathrm{\_w\_uniform\_jej2}} \cdot \mathrm{GU}_{\mathrm{\_RXEFF\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_RXEFF\_ile1}} &= \frac{\mathrm{GU}_{\mathrm{\_w\_uniform\_ile1}} \cdot \mathrm{GU}_{\mathrm{\_RXEFF\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}} \\[1ex]
v_{\mathrm{GU\_\_RXEFF\_ile2}} &= \frac{\mathrm{GU}_{\mathrm{\_w\_uniform\_ile2}} \cdot \mathrm{GU}_{\mathrm{\_RXEFF\_k}} \cdot \mathrm{Vsi} \cdot \mathrm{fu}_{\mathrm{rap\_m}}}{\mathrm{GU}_{\mathrm{\_K\_mu\_rap\_m}}} \cdot \mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}} \\[1ex]
v_{\mathrm{SP\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{Qsp} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{SP\_\_J\_out\_pl\_rap}} &= \mathrm{Qsp} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{sp\_rap}} \\[1ex]
v_{\mathrm{SP\_\_J\_ti\_rap}} &= \mathrm{SP}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{SP}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{SP}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{SP\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{Qsp} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{SP\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qsp} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{sp\_rap\_m}} \\[1ex]
v_{\mathrm{PA\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{Qpa} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{PA\_\_J\_out\_pl\_rap}} &= \mathrm{Qpa} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{pa\_rap}} \\[1ex]
v_{\mathrm{PA\_\_J\_ti\_rap}} &= \mathrm{PA}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{PA}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{PA}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{PA\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{Qpa} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{PA\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qpa} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{pa\_rap\_m}} \\[1ex]
v_{\mathrm{MU\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{Qmu} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{MU\_\_J\_out\_pl\_rap}} &= \mathrm{Qmu} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{mu\_rap}} \\[1ex]
v_{\mathrm{MU\_\_J\_ti\_rap}} &= \mathrm{MU}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{MU}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{MU}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{MU\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{Qmu} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{MU\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qmu} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{mu\_rap\_m}} \\[1ex]
v_{\mathrm{MU\_\_J\_slow\_rap}} &= \mathrm{kslow}_{\mathrm{rap}} \cdot \mathrm{MU}_{\mathrm{\_Vti}} \cdot \mathopen{}\left(\mathrm{Kpslow}_{\mathrm{rap}} \cdot \mathrm{MU}_{\mathrm{\_Cti\_rap}} - \mathrm{MU}_{\mathrm{\_Cslow\_rap}}\right) \\[1ex]
v_{\mathrm{SK\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{Qsk} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{SK\_\_J\_out\_pl\_rap}} &= \mathrm{Qsk} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{sk\_rap}} \\[1ex]
v_{\mathrm{SK\_\_J\_ti\_rap}} &= \mathrm{SK}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{SK}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{SK}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{SK\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{Qsk} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{SK\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qsk} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{sk\_rap\_m}} \\[1ex]
v_{\mathrm{SK\_\_J\_slow\_rap}} &= \mathrm{kslow}_{\mathrm{rap}} \cdot \mathrm{SK}_{\mathrm{\_Vti}} \cdot \mathopen{}\left(\mathrm{Kpslow}_{\mathrm{rap}} \cdot \mathrm{SK}_{\mathrm{\_Cti\_rap}} - \mathrm{SK}_{\mathrm{\_Cslow\_rap}}\right) \\[1ex]
v_{\mathrm{AD\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{Qad} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{AD\_\_J\_out\_pl\_rap}} &= \mathrm{Qad} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{ad\_rap}} \\[1ex]
v_{\mathrm{AD\_\_J\_ti\_rap}} &= \mathrm{AD}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{AD}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{AD}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{AD\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{Qad} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{AD\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qad} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{ad\_rap\_m}} \\[1ex]
v_{\mathrm{AD\_\_J\_slow\_rap}} &= \mathrm{kslow}_{\mathrm{rap}} \cdot \mathrm{AD}_{\mathrm{\_Vti}} \cdot \mathopen{}\left(\mathrm{Kpslow}_{\mathrm{rap}} \cdot \mathrm{AD}_{\mathrm{\_Cti\_rap}} - \mathrm{AD}_{\mathrm{\_Cslow\_rap}}\right) \\[1ex]
v_{\mathrm{BO\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{Qbo} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{BO\_\_J\_out\_pl\_rap}} &= \mathrm{Qbo} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{bo\_rap}} \\[1ex]
v_{\mathrm{BO\_\_J\_ti\_rap}} &= \mathrm{BO}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{BO}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{BO}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{BO\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{Qbo} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{BO\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qbo} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{bo\_rap\_m}} \\[1ex]
v_{\mathrm{BO\_\_J\_slow\_rap}} &= \mathrm{kslow}_{\mathrm{rap}} \cdot \mathrm{BO}_{\mathrm{\_Vti}} \cdot \mathopen{}\left(\mathrm{Kpslow}_{\mathrm{rap}} \cdot \mathrm{BO}_{\mathrm{\_Cti\_rap}} - \mathrm{BO}_{\mathrm{\_Cslow\_rap}}\right) \\[1ex]
v_{\mathrm{GO\_\_J\_in\_ar\_pl\_rap}} &= \mathrm{Qgo} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Car}_{\mathrm{rap}} \\[1ex]
v_{\mathrm{GO\_\_J\_out\_pl\_rap}} &= \mathrm{Qgo} \cdot \mathrm{BP}_{\mathrm{rap}} \cdot \mathrm{Cout}_{\mathrm{go\_rap}} \\[1ex]
v_{\mathrm{GO\_\_J\_ti\_rap}} &= \mathrm{GO}_{\mathrm{\_PS\_rap}} \cdot \mathrm{fu}_{\mathrm{rap}} \cdot \mathopen{}\left(\mathrm{GO}_{\mathrm{\_Cpl\_rap}} - \frac{\mathrm{GO}_{\mathrm{\_Cti\_rap}}}{\mathrm{Kp}_{\mathrm{rap}}}\right) \\[1ex]
v_{\mathrm{GO\_\_J\_in\_ar\_pl\_rap\_m}} &= \mathrm{Qgo} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Car}_{\mathrm{rap\_m}} \\[1ex]
v_{\mathrm{GO\_\_J\_out\_pl\_rap\_m}} &= \mathrm{Qgo} \cdot \mathrm{BP}_{\mathrm{rap\_m}} \cdot \mathrm{Cout}_{\mathrm{go\_rap\_m}} \\[1ex]
v_{\mathrm{GO\_\_J\_slow\_rap}} &= \mathrm{kslow}_{\mathrm{rap}} \cdot \mathrm{GO}_{\mathrm{\_Vti}} \cdot \mathopen{}\left(\mathrm{Kpslow}_{\mathrm{rap}} \cdot \mathrm{GO}_{\mathrm{\_Cti\_rap}} - \mathrm{GO}_{\mathrm{\_Cslow\_rap}}\right)
\end{aligned}
$$

## ODE system

The states change in time with the rates of the reactions and the rate rules:

$$
\begin{aligned}
\frac{\mathrm{d} \,\mathrm{Car}_{\mathrm{rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Var}_{\mathrm{pl\_rap}}} \Bigl( v_{\mathrm{LU\_\_J\_out\_pl\_rap}} - v_{\mathrm{HE\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{BR\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{LI\_\_J\_in\_ar\_pl\_rap}} \\
&\quad {} - v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_rap}} - v_{\mathrm{KI\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{ST\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{GU\_\_J\_in\_ar\_pl\_rap}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_du\_rap}} - v_{\mathrm{GU\_\_J\_mu\_in\_du\_rap}} - v_{\mathrm{GU\_\_J\_mu\_blood\_jej1\_rap}} - v_{\mathrm{GU\_\_J\_mu\_in\_jej1\_rap}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_jej2\_rap}} - v_{\mathrm{GU\_\_J\_mu\_in\_jej2\_rap}} - v_{\mathrm{GU\_\_J\_mu\_blood\_ile1\_rap}} - v_{\mathrm{GU\_\_J\_mu\_in\_ile1\_rap}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_ile2\_rap}} - v_{\mathrm{GU\_\_J\_mu\_in\_ile2\_rap}} - v_{\mathrm{GU\_\_J\_mu\_blood\_cae\_rap}} - v_{\mathrm{GU\_\_J\_mu\_in\_cae\_rap}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_asc\_rap}} - v_{\mathrm{GU\_\_J\_mu\_in\_asc\_rap}} - v_{\mathrm{GU\_\_J\_mu\_blood\_tra\_rap}} - v_{\mathrm{GU\_\_J\_mu\_in\_tra\_rap}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_des\_rap}} - v_{\mathrm{GU\_\_J\_mu\_in\_des\_rap}} - v_{\mathrm{GU\_\_J\_mu\_blood\_sig\_rap}} - v_{\mathrm{GU\_\_J\_mu\_in\_sig\_rap}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_rec\_rap}} - v_{\mathrm{GU\_\_J\_mu\_in\_rec\_rap}} - v_{\mathrm{SP\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{PA\_\_J\_in\_ar\_pl\_rap}} \\
&\quad {} - v_{\mathrm{MU\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{SK\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{AD\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{BO\_\_J\_in\_ar\_pl\_rap}} \\
&\quad {} - v_{\mathrm{GO\_\_J\_in\_ar\_pl\_rap}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Car}_{\mathrm{rap\_m}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Var}_{\mathrm{pl\_rap\_m}}} \Bigl( v_{\mathrm{LU\_\_J\_out\_pl\_rap\_m}} - v_{\mathrm{HE\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{BR\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{LI\_\_J\_in\_ar\_pl\_rap\_m}} \\
&\quad {} - v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_rap\_m}} - v_{\mathrm{KI\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{ST\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{GU\_\_J\_in\_ar\_pl\_rap\_m}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_du\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_in\_du\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_blood\_jej1\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_in\_jej1\_rap\_m}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_jej2\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_in\_jej2\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_blood\_ile1\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_in\_ile1\_rap\_m}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_ile2\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_in\_ile2\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_blood\_cae\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_in\_cae\_rap\_m}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_asc\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_in\_asc\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_blood\_tra\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_in\_tra\_rap\_m}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_des\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_in\_des\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_blood\_sig\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_in\_sig\_rap\_m}} \\
&\quad {} - v_{\mathrm{GU\_\_J\_mu\_blood\_rec\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_in\_rec\_rap\_m}} - v_{\mathrm{SP\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{PA\_\_J\_in\_ar\_pl\_rap\_m}} \\
&\quad {} - v_{\mathrm{MU\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{SK\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{AD\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{BO\_\_J\_in\_ar\_pl\_rap\_m}} \\
&\quad {} - v_{\mathrm{GO\_\_J\_in\_ar\_pl\_rap\_m}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cve}_{\mathrm{rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vve}_{\mathrm{pl\_rap}}} \Bigl( v_{\mathrm{J\_iv\_rap}} - v_{\mathrm{LU\_\_J\_in\_ve\_pl\_rap}} + v_{\mathrm{HE\_\_J\_out\_pl\_rap}} + v_{\mathrm{BR\_\_J\_out\_pl\_rap}} \\
&\quad {} + v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_rap}} + v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_rap}} + v_{\mathrm{LI\_\_J\_out\_pl\_rap}} + v_{\mathrm{KI\_\_J\_out\_pl\_rap}} \\
&\quad {} + v_{\mathrm{MU\_\_J\_out\_pl\_rap}} + v_{\mathrm{SK\_\_J\_out\_pl\_rap}} + v_{\mathrm{AD\_\_J\_out\_pl\_rap}} + v_{\mathrm{BO\_\_J\_out\_pl\_rap}} \\
&\quad {} + v_{\mathrm{GO\_\_J\_out\_pl\_rap}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cve}_{\mathrm{rap\_m}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vve}_{\mathrm{pl\_rap\_m}}} \Bigl( -v_{\mathrm{LU\_\_J\_in\_ve\_pl\_rap\_m}} + v_{\mathrm{HE\_\_J\_out\_pl\_rap\_m}} + v_{\mathrm{BR\_\_J\_out\_pl\_rap\_m}} + v_{\mathrm{LI\_\_J\_shunt\_ar\_pl\_rap\_m}} \\
&\quad {} + v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_rap\_m}} + v_{\mathrm{LI\_\_J\_out\_pl\_rap\_m}} + v_{\mathrm{KI\_\_J\_out\_pl\_rap\_m}} + v_{\mathrm{MU\_\_J\_out\_pl\_rap\_m}} \\
&\quad {} + v_{\mathrm{SK\_\_J\_out\_pl\_rap\_m}} + v_{\mathrm{AD\_\_J\_out\_pl\_rap\_m}} + v_{\mathrm{BO\_\_J\_out\_pl\_rap\_m}} + v_{\mathrm{GO\_\_J\_out\_pl\_rap\_m}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cpo}_{\mathrm{rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vpo}_{\mathrm{pl\_rap}}} \Bigl( -v_{\mathrm{LI\_\_J\_in\_po\_pl\_rap}} - v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_rap}} + v_{\mathrm{ST\_\_J\_out\_pl\_rap}} + v_{\mathrm{GU\_\_J\_out\_pl\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_du\_rap}} + v_{\mathrm{GU\_\_J\_mu\_out\_du\_rap}} + v_{\mathrm{GU\_\_J\_mu\_blood\_jej1\_rap}} + v_{\mathrm{GU\_\_J\_mu\_out\_jej1\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_jej2\_rap}} + v_{\mathrm{GU\_\_J\_mu\_out\_jej2\_rap}} + v_{\mathrm{GU\_\_J\_mu\_blood\_ile1\_rap}} + v_{\mathrm{GU\_\_J\_mu\_out\_ile1\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_ile2\_rap}} + v_{\mathrm{GU\_\_J\_mu\_out\_ile2\_rap}} + v_{\mathrm{GU\_\_J\_mu\_blood\_cae\_rap}} + v_{\mathrm{GU\_\_J\_mu\_out\_cae\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_asc\_rap}} + v_{\mathrm{GU\_\_J\_mu\_out\_asc\_rap}} + v_{\mathrm{GU\_\_J\_mu\_blood\_tra\_rap}} + v_{\mathrm{GU\_\_J\_mu\_out\_tra\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_des\_rap}} + v_{\mathrm{GU\_\_J\_mu\_out\_des\_rap}} + v_{\mathrm{GU\_\_J\_mu\_blood\_sig\_rap}} + v_{\mathrm{GU\_\_J\_mu\_out\_sig\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_rec\_rap}} + v_{\mathrm{GU\_\_J\_mu\_out\_rec\_rap}} + v_{\mathrm{SP\_\_J\_out\_pl\_rap}} + v_{\mathrm{PA\_\_J\_out\_pl\_rap}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cpo}_{\mathrm{rap\_m}}}{\mathrm{d} t} &= \frac{1}{\mathrm{Vpo}_{\mathrm{pl\_rap\_m}}} \Bigl( -v_{\mathrm{LI\_\_J\_in\_po\_pl\_rap\_m}} - v_{\mathrm{LI\_\_J\_shunt\_po\_pl\_rap\_m}} + v_{\mathrm{ST\_\_J\_out\_pl\_rap\_m}} + v_{\mathrm{GU\_\_J\_out\_pl\_rap\_m}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_du\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_out\_du\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_blood\_jej1\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_out\_jej1\_rap\_m}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_jej2\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_out\_jej2\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_blood\_ile1\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_out\_ile1\_rap\_m}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_ile2\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_out\_ile2\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_blood\_cae\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_out\_cae\_rap\_m}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_asc\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_out\_asc\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_blood\_tra\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_out\_tra\_rap\_m}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_des\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_out\_des\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_blood\_sig\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_out\_sig\_rap\_m}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_mu\_blood\_rec\_rap\_m}} + v_{\mathrm{GU\_\_J\_mu\_out\_rec\_rap\_m}} + v_{\mathrm{SP\_\_J\_out\_pl\_rap\_m}} + v_{\mathrm{PA\_\_J\_out\_pl\_rap\_m}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{Afeces}_{\mathrm{rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_feces\_du\_rap}} + v_{\mathrm{GU\_\_J\_feces\_jej1\_rap}} + v_{\mathrm{GU\_\_J\_feces\_jej2\_rap}} + v_{\mathrm{GU\_\_J\_feces\_ile1\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_feces\_ile2\_rap}} + v_{\mathrm{GU\_\_J\_feces\_cae\_rap}} + v_{\mathrm{GU\_\_J\_feces\_asc\_rap}} + v_{\mathrm{GU\_\_J\_feces\_tra\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_feces\_des\_rap}} + v_{\mathrm{GU\_\_J\_feces\_sig\_rap}} + v_{\mathrm{GU\_\_J\_tr\_rec\_rap}} + v_{\mathrm{GU\_\_J\_feces\_rec\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_trs\_rec\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cbile}_{\mathrm{rap}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{GU\_\_J\_bile\_rap}}}{\mathrm{Vbile}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Aurine}_{\mathrm{rap\_m}}}{\mathrm{d} t} &= v_{\mathrm{KI\_\_J\_gfr\_rap\_m}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Afeces}_{\mathrm{rap\_m}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_tr\_rec\_rap\_m}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{Cbile}_{\mathrm{rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_RXBEX}} - v_{\mathrm{GU\_\_J\_bile\_rap\_m}}}{\mathrm{Vbile}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LU}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LU\_\_J\_in\_ve\_pl\_rap}} - v_{\mathrm{LU\_\_J\_out\_pl\_rap}} - v_{\mathrm{LU\_\_J\_ti\_rap}}}{\mathrm{LU}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LU}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LU\_\_J\_ti\_rap}}}{\mathrm{LU}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LU}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LU\_\_J\_in\_ve\_pl\_rap\_m}} - v_{\mathrm{LU\_\_J\_out\_pl\_rap\_m}}}{\mathrm{LU}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{HE}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{HE\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{HE\_\_J\_out\_pl\_rap}} - v_{\mathrm{HE\_\_J\_ti\_rap}}}{\mathrm{HE}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{HE}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{HE\_\_J\_ti\_rap}} - v_{\mathrm{HE\_\_J\_slow\_rap}}}{\mathrm{HE}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{HE}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{HE\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{HE\_\_J\_out\_pl\_rap\_m}}}{\mathrm{HE}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{HE}_{\mathrm{\_Cslow\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{HE\_\_J\_slow\_rap}}}{\mathrm{HE}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BR}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BR\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{BR\_\_J\_out\_pl\_rap}} - v_{\mathrm{BR\_\_J\_ti\_rap}}}{\mathrm{BR}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BR}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BR\_\_J\_ti\_rap}} - v_{\mathrm{BR\_\_J\_slow\_rap}}}{\mathrm{BR}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BR}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BR\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{BR\_\_J\_out\_pl\_rap\_m}}}{\mathrm{BR}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BR}_{\mathrm{\_Cslow\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BR\_\_J\_slow\_rap}}}{\mathrm{BR}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_in\_ar\_pl\_rap}} + v_{\mathrm{LI\_\_J\_in\_po\_pl\_rap}} - v_{\mathrm{LI\_\_J\_out\_pl\_rap}} - v_{\mathrm{LI\_\_J\_ti\_rap}}}{\mathrm{LI}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_ti\_rap}} - v_{\mathrm{LI\_\_RAP2RX}} - v_{\mathrm{LI\_\_RAP2RX5}}}{\mathrm{LI}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_in\_ar\_pl\_rap\_m}} + v_{\mathrm{LI\_\_J\_in\_po\_pl\_rap\_m}} - v_{\mathrm{LI\_\_J\_out\_pl\_rap\_m}} - v_{\mathrm{LI\_\_J\_is\_rap\_m}}}{\mathrm{LI}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cis\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_is\_rap\_m}} - v_{\mathrm{LI\_\_J\_ic\_rap\_m}}}{\mathrm{LI}_{\mathrm{\_Vis}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{LI}_{\mathrm{\_Cic\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{LI\_\_J\_ic\_rap\_m}} + v_{\mathrm{LI\_\_RAP2RX}} + v_{\mathrm{LI\_\_RAP2RX5}} - v_{\mathrm{LI\_\_RXBEX}}}{\mathrm{LI}_{\mathrm{\_Vic}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{KI}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{KI\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{KI\_\_J\_out\_pl\_rap}} - v_{\mathrm{KI\_\_J\_ti\_rap}}}{\mathrm{KI}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{KI}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{KI\_\_J\_ti\_rap}}}{\mathrm{KI}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{KI}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{KI\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{KI\_\_J\_out\_pl\_rap\_m}} - v_{\mathrm{KI\_\_J\_gfr\_rap\_m}}}{\mathrm{KI}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{ST}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{ST\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{ST\_\_J\_out\_pl\_rap}} - v_{\mathrm{ST\_\_J\_ti\_rap}}}{\mathrm{ST}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{ST}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{ST\_\_J\_ti\_rap}}}{\mathrm{ST}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{ST}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{ST\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{ST\_\_J\_out\_pl\_rap\_m}}}{\mathrm{ST}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{GU\_\_J\_out\_pl\_rap}} - v_{\mathrm{GU\_\_J\_ti\_rap}}}{\mathrm{GU}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_ti\_rap}}}{\mathrm{GU}_{\mathrm{\_Vti\_wall}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vmu\_du}}} \Bigl( v_{\mathrm{GU\_\_J\_mu\_in\_du\_rap}} - v_{\mathrm{GU\_\_J\_mu\_out\_du\_rap}} + v_{\mathrm{GU\_\_J\_abs\_du\_rap}} - v_{\mathrm{GU\_\_RAP2RXGU\_du}} \\
&\quad {} - v_{\mathrm{GU\_\_RAP2RX5GU\_du}} - v_{\mathrm{GU\_\_RAPPG\_du}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vmu\_jej1}}} \Bigl( v_{\mathrm{GU\_\_J\_mu\_in\_jej1\_rap}} - v_{\mathrm{GU\_\_J\_mu\_out\_jej1\_rap}} + v_{\mathrm{GU\_\_J\_abs\_jej1\_rap}} - v_{\mathrm{GU\_\_RAP2RXGU\_jej1}} \\
&\quad {} - v_{\mathrm{GU\_\_RAP2RX5GU\_jej1}} - v_{\mathrm{GU\_\_RAPPG\_jej1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vmu\_jej2}}} \Bigl( v_{\mathrm{GU\_\_J\_mu\_in\_jej2\_rap}} - v_{\mathrm{GU\_\_J\_mu\_out\_jej2\_rap}} + v_{\mathrm{GU\_\_J\_abs\_jej2\_rap}} - v_{\mathrm{GU\_\_RAP2RXGU\_jej2}} \\
&\quad {} - v_{\mathrm{GU\_\_RAP2RX5GU\_jej2}} - v_{\mathrm{GU\_\_RAPPG\_jej2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vmu\_ile1}}} \Bigl( v_{\mathrm{GU\_\_J\_mu\_in\_ile1\_rap}} - v_{\mathrm{GU\_\_J\_mu\_out\_ile1\_rap}} + v_{\mathrm{GU\_\_J\_abs\_ile1\_rap}} - v_{\mathrm{GU\_\_RAP2RXGU\_ile1}} \\
&\quad {} - v_{\mathrm{GU\_\_RAP2RX5GU\_ile1}} - v_{\mathrm{GU\_\_RAPPG\_ile1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \Bigl( v_{\mathrm{GU\_\_J\_mu\_in\_ile2\_rap}} - v_{\mathrm{GU\_\_J\_mu\_out\_ile2\_rap}} + v_{\mathrm{GU\_\_J\_abs\_ile2\_rap}} - v_{\mathrm{GU\_\_RAP2RXGU\_ile2}} \\
&\quad {} - v_{\mathrm{GU\_\_RAP2RX5GU\_ile2}} - v_{\mathrm{GU\_\_RAPPG\_ile2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_cae\_rap}} - v_{\mathrm{GU\_\_J\_mu\_out\_cae\_rap}} + v_{\mathrm{GU\_\_J\_abs\_cae\_rap}}}{\mathrm{GU}_{\mathrm{\_Vmu\_cae}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_asc\_rap}} - v_{\mathrm{GU\_\_J\_mu\_out\_asc\_rap}} + v_{\mathrm{GU\_\_J\_abs\_asc\_rap}}}{\mathrm{GU}_{\mathrm{\_Vmu\_asc}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_tra\_rap}} - v_{\mathrm{GU\_\_J\_mu\_out\_tra\_rap}} + v_{\mathrm{GU\_\_J\_abs\_tra\_rap}}}{\mathrm{GU}_{\mathrm{\_Vmu\_tra}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_des\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_des\_rap}} - v_{\mathrm{GU\_\_J\_mu\_out\_des\_rap}} + v_{\mathrm{GU\_\_J\_abs\_des\_rap}}}{\mathrm{GU}_{\mathrm{\_Vmu\_des}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_sig\_rap}} - v_{\mathrm{GU\_\_J\_mu\_out\_sig\_rap}} + v_{\mathrm{GU\_\_J\_abs\_sig\_rap}}}{\mathrm{GU}_{\mathrm{\_Vmu\_sig}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_rec\_rap}} - v_{\mathrm{GU\_\_J\_mu\_out\_rec\_rap}} + v_{\mathrm{GU\_\_J\_abs\_rec\_rap}}}{\mathrm{GU}_{\mathrm{\_Vmu\_rec}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_st\_rap}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{GU\_\_J\_tr\_st\_rap}} + v_{\mathrm{GU\_\_J\_po\_rap}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_st}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_du\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_du}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_st\_rap}} - v_{\mathrm{GU\_\_J\_tr\_du\_rap}} - v_{\mathrm{GU\_\_J\_abs\_du\_rap}} - v_{\mathrm{GU\_\_J\_feces\_du\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_bile\_rap}} + v_{\mathrm{GU\_\_J\_dis\_du\_rap}} + v_{\mathrm{GU\_\_RAPPG\_du}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_du\_rap}} - v_{\mathrm{GU\_\_J\_tr\_jej1\_rap}} - v_{\mathrm{GU\_\_J\_abs\_jej1\_rap}} - v_{\mathrm{GU\_\_J\_feces\_jej1\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_dis\_jej1\_rap}} + v_{\mathrm{GU\_\_RAPPG\_jej1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_jej1\_rap}} - v_{\mathrm{GU\_\_J\_tr\_jej2\_rap}} - v_{\mathrm{GU\_\_J\_abs\_jej2\_rap}} - v_{\mathrm{GU\_\_J\_feces\_jej2\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_dis\_jej2\_rap}} + v_{\mathrm{GU\_\_RAPPG\_jej2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_jej2\_rap}} - v_{\mathrm{GU\_\_J\_tr\_ile1\_rap}} - v_{\mathrm{GU\_\_J\_abs\_ile1\_rap}} - v_{\mathrm{GU\_\_J\_feces\_ile1\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_dis\_ile1\_rap}} + v_{\mathrm{GU\_\_RAPPG\_ile1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_ile1\_rap}} - v_{\mathrm{GU\_\_J\_tr\_ile2\_rap}} - v_{\mathrm{GU\_\_J\_abs\_ile2\_rap}} - v_{\mathrm{GU\_\_J\_feces\_ile2\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_dis\_ile2\_rap}} + v_{\mathrm{GU\_\_RAPPG\_ile2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_ile2\_rap}} - v_{\mathrm{GU\_\_J\_tr\_cae\_rap}} - v_{\mathrm{GU\_\_J\_abs\_cae\_rap}} - v_{\mathrm{GU\_\_J\_feces\_cae\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_dis\_cae\_rap}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_cae\_rap}} - v_{\mathrm{GU\_\_J\_tr\_asc\_rap}} - v_{\mathrm{GU\_\_J\_abs\_asc\_rap}} - v_{\mathrm{GU\_\_J\_feces\_asc\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_dis\_asc\_rap}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_asc\_rap}} - v_{\mathrm{GU\_\_J\_tr\_tra\_rap}} - v_{\mathrm{GU\_\_J\_abs\_tra\_rap}} - v_{\mathrm{GU\_\_J\_feces\_tra\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_dis\_tra\_rap}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_des\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_des}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_tra\_rap}} - v_{\mathrm{GU\_\_J\_tr\_des\_rap}} - v_{\mathrm{GU\_\_J\_abs\_des\_rap}} - v_{\mathrm{GU\_\_J\_feces\_des\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_dis\_des\_rap}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_des\_rap}} - v_{\mathrm{GU\_\_J\_tr\_sig\_rap}} - v_{\mathrm{GU\_\_J\_abs\_sig\_rap}} - v_{\mathrm{GU\_\_J\_feces\_sig\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_dis\_sig\_rap}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_sig\_rap}} - v_{\mathrm{GU\_\_J\_tr\_rec\_rap}} - v_{\mathrm{GU\_\_J\_abs\_rec\_rap}} - v_{\mathrm{GU\_\_J\_feces\_rec\_rap}} \\
&\quad {} + v_{\mathrm{GU\_\_J\_dis\_rec\_rap}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_du\_rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_st\_rap}} - v_{\mathrm{GU\_\_J\_dis\_du\_rap}} - v_{\mathrm{GU\_\_J\_trs\_du\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_jej1\_rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_du\_rap}} - v_{\mathrm{GU\_\_J\_dis\_jej1\_rap}} - v_{\mathrm{GU\_\_J\_trs\_jej1\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_jej2\_rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_jej1\_rap}} - v_{\mathrm{GU\_\_J\_dis\_jej2\_rap}} - v_{\mathrm{GU\_\_J\_trs\_jej2\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_ile1\_rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_jej2\_rap}} - v_{\mathrm{GU\_\_J\_dis\_ile1\_rap}} - v_{\mathrm{GU\_\_J\_trs\_ile1\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_ile2\_rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_ile1\_rap}} - v_{\mathrm{GU\_\_J\_dis\_ile2\_rap}} - v_{\mathrm{GU\_\_J\_trs\_ile2\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_cae\_rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_ile2\_rap}} - v_{\mathrm{GU\_\_J\_dis\_cae\_rap}} - v_{\mathrm{GU\_\_J\_trs\_cae\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_asc\_rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_cae\_rap}} - v_{\mathrm{GU\_\_J\_dis\_asc\_rap}} - v_{\mathrm{GU\_\_J\_trs\_asc\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_tra\_rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_asc\_rap}} - v_{\mathrm{GU\_\_J\_dis\_tra\_rap}} - v_{\mathrm{GU\_\_J\_trs\_tra\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_des\_rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_tra\_rap}} - v_{\mathrm{GU\_\_J\_dis\_des\_rap}} - v_{\mathrm{GU\_\_J\_trs\_des\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_sig\_rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_des\_rap}} - v_{\mathrm{GU\_\_J\_dis\_sig\_rap}} - v_{\mathrm{GU\_\_J\_trs\_sig\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Asolid\_rec\_rap}}}{\mathrm{d} t} &= v_{\mathrm{GU\_\_J\_trs\_sig\_rap}} - v_{\mathrm{GU\_\_J\_dis\_rec\_rap}} - v_{\mathrm{GU\_\_J\_trs\_rec\_rap}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{GU\_\_J\_out\_pl\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_du\_rap\_m}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vmu\_du}}} \Bigl( v_{\mathrm{GU\_\_J\_mu\_in\_du\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_out\_du\_rap\_m}} + v_{\mathrm{GU\_\_J\_abs\_du\_rap\_m}} + v_{\mathrm{GU\_\_RAP2RXGU\_du}} \\
&\quad {} + v_{\mathrm{GU\_\_RAP2RX5GU\_du}} - v_{\mathrm{GU\_\_RXEFF\_du}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_jej1\_rap\_m}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vmu\_jej1}}} \Bigl( v_{\mathrm{GU\_\_J\_mu\_in\_jej1\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_out\_jej1\_rap\_m}} + v_{\mathrm{GU\_\_J\_abs\_jej1\_rap\_m}} + v_{\mathrm{GU\_\_RAP2RXGU\_jej1}} \\
&\quad {} + v_{\mathrm{GU\_\_RAP2RX5GU\_jej1}} - v_{\mathrm{GU\_\_RXEFF\_jej1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_jej2\_rap\_m}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vmu\_jej2}}} \Bigl( v_{\mathrm{GU\_\_J\_mu\_in\_jej2\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_out\_jej2\_rap\_m}} + v_{\mathrm{GU\_\_J\_abs\_jej2\_rap\_m}} + v_{\mathrm{GU\_\_RAP2RXGU\_jej2}} \\
&\quad {} + v_{\mathrm{GU\_\_RAP2RX5GU\_jej2}} - v_{\mathrm{GU\_\_RXEFF\_jej2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_ile1\_rap\_m}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vmu\_ile1}}} \Bigl( v_{\mathrm{GU\_\_J\_mu\_in\_ile1\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_out\_ile1\_rap\_m}} + v_{\mathrm{GU\_\_J\_abs\_ile1\_rap\_m}} + v_{\mathrm{GU\_\_RAP2RXGU\_ile1}} \\
&\quad {} + v_{\mathrm{GU\_\_RAP2RX5GU\_ile1}} - v_{\mathrm{GU\_\_RXEFF\_ile1}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_ile2\_rap\_m}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vmu\_ile2}}} \Bigl( v_{\mathrm{GU\_\_J\_mu\_in\_ile2\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_out\_ile2\_rap\_m}} + v_{\mathrm{GU\_\_J\_abs\_ile2\_rap\_m}} + v_{\mathrm{GU\_\_RAP2RXGU\_ile2}} \\
&\quad {} + v_{\mathrm{GU\_\_RAP2RX5GU\_ile2}} - v_{\mathrm{GU\_\_RXEFF\_ile2}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_cae\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_cae\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_out\_cae\_rap\_m}} + v_{\mathrm{GU\_\_J\_abs\_cae\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vmu\_cae}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_asc\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_asc\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_out\_asc\_rap\_m}} + v_{\mathrm{GU\_\_J\_abs\_asc\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vmu\_asc}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_tra\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_tra\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_out\_tra\_rap\_m}} + v_{\mathrm{GU\_\_J\_abs\_tra\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vmu\_tra}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_des\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_des\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_out\_des\_rap\_m}} + v_{\mathrm{GU\_\_J\_abs\_des\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vmu\_des}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_sig\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_sig\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_out\_sig\_rap\_m}} + v_{\mathrm{GU\_\_J\_abs\_sig\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vmu\_sig}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Cmu\_rec\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_mu\_in\_rec\_rap\_m}} - v_{\mathrm{GU\_\_J\_mu\_out\_rec\_rap\_m}} + v_{\mathrm{GU\_\_J\_abs\_rec\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vmu\_rec}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_st\_rap\_m}}}{\mathrm{d} t} &= \frac{-v_{\mathrm{GU\_\_J\_tr\_st\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_st}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_du\_rap\_m}}}{\mathrm{d} t} &= \frac{1}{\mathrm{GU}_{\mathrm{\_Vlumen\_du}}} \Bigl( v_{\mathrm{GU\_\_J\_tr\_st\_rap\_m}} - v_{\mathrm{GU\_\_J\_tr\_du\_rap\_m}} - v_{\mathrm{GU\_\_J\_abs\_du\_rap\_m}} + v_{\mathrm{GU\_\_J\_bile\_rap\_m}} \\
&\quad {} + v_{\mathrm{GU\_\_RXEFF\_du}} \Bigr) \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_jej1\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_du\_rap\_m}} - v_{\mathrm{GU\_\_J\_tr\_jej1\_rap\_m}} - v_{\mathrm{GU\_\_J\_abs\_jej1\_rap\_m}} + v_{\mathrm{GU\_\_RXEFF\_jej1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_jej1}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_jej2\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_jej1\_rap\_m}} - v_{\mathrm{GU\_\_J\_tr\_jej2\_rap\_m}} - v_{\mathrm{GU\_\_J\_abs\_jej2\_rap\_m}} + v_{\mathrm{GU\_\_RXEFF\_jej2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_jej2}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_ile1\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_jej2\_rap\_m}} - v_{\mathrm{GU\_\_J\_tr\_ile1\_rap\_m}} - v_{\mathrm{GU\_\_J\_abs\_ile1\_rap\_m}} + v_{\mathrm{GU\_\_RXEFF\_ile1}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_ile1}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_ile2\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_ile1\_rap\_m}} - v_{\mathrm{GU\_\_J\_tr\_ile2\_rap\_m}} - v_{\mathrm{GU\_\_J\_abs\_ile2\_rap\_m}} + v_{\mathrm{GU\_\_RXEFF\_ile2}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_ile2}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_cae\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_ile2\_rap\_m}} - v_{\mathrm{GU\_\_J\_tr\_cae\_rap\_m}} - v_{\mathrm{GU\_\_J\_abs\_cae\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_cae}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_asc\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_cae\_rap\_m}} - v_{\mathrm{GU\_\_J\_tr\_asc\_rap\_m}} - v_{\mathrm{GU\_\_J\_abs\_asc\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_asc}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_tra\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_asc\_rap\_m}} - v_{\mathrm{GU\_\_J\_tr\_tra\_rap\_m}} - v_{\mathrm{GU\_\_J\_abs\_tra\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_tra}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_des\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_tra\_rap\_m}} - v_{\mathrm{GU\_\_J\_tr\_des\_rap\_m}} - v_{\mathrm{GU\_\_J\_abs\_des\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_des}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_sig\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_des\_rap\_m}} - v_{\mathrm{GU\_\_J\_tr\_sig\_rap\_m}} - v_{\mathrm{GU\_\_J\_abs\_sig\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_sig}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GU}_{\mathrm{\_Clumen\_rec\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GU\_\_J\_tr\_sig\_rap\_m}} - v_{\mathrm{GU\_\_J\_tr\_rec\_rap\_m}} - v_{\mathrm{GU\_\_J\_abs\_rec\_rap\_m}}}{\mathrm{GU}_{\mathrm{\_Vlumen\_rec}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SP}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SP\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{SP\_\_J\_out\_pl\_rap}} - v_{\mathrm{SP\_\_J\_ti\_rap}}}{\mathrm{SP}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SP}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SP\_\_J\_ti\_rap}}}{\mathrm{SP}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SP}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SP\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{SP\_\_J\_out\_pl\_rap\_m}}}{\mathrm{SP}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PA}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{PA\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{PA\_\_J\_out\_pl\_rap}} - v_{\mathrm{PA\_\_J\_ti\_rap}}}{\mathrm{PA}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PA}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{PA\_\_J\_ti\_rap}}}{\mathrm{PA}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PA}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{PA\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{PA\_\_J\_out\_pl\_rap\_m}}}{\mathrm{PA}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{MU}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{MU\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{MU\_\_J\_out\_pl\_rap}} - v_{\mathrm{MU\_\_J\_ti\_rap}}}{\mathrm{MU}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{MU}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{MU\_\_J\_ti\_rap}} - v_{\mathrm{MU\_\_J\_slow\_rap}}}{\mathrm{MU}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{MU}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{MU\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{MU\_\_J\_out\_pl\_rap\_m}}}{\mathrm{MU}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{MU}_{\mathrm{\_Cslow\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{MU\_\_J\_slow\_rap}}}{\mathrm{MU}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SK}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SK\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{SK\_\_J\_out\_pl\_rap}} - v_{\mathrm{SK\_\_J\_ti\_rap}}}{\mathrm{SK}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SK}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SK\_\_J\_ti\_rap}} - v_{\mathrm{SK\_\_J\_slow\_rap}}}{\mathrm{SK}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SK}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SK\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{SK\_\_J\_out\_pl\_rap\_m}}}{\mathrm{SK}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{SK}_{\mathrm{\_Cslow\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{SK\_\_J\_slow\_rap}}}{\mathrm{SK}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{AD}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{AD\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{AD\_\_J\_out\_pl\_rap}} - v_{\mathrm{AD\_\_J\_ti\_rap}}}{\mathrm{AD}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{AD}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{AD\_\_J\_ti\_rap}} - v_{\mathrm{AD\_\_J\_slow\_rap}}}{\mathrm{AD}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{AD}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{AD\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{AD\_\_J\_out\_pl\_rap\_m}}}{\mathrm{AD}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{AD}_{\mathrm{\_Cslow\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{AD\_\_J\_slow\_rap}}}{\mathrm{AD}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BO}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BO\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{BO\_\_J\_out\_pl\_rap}} - v_{\mathrm{BO\_\_J\_ti\_rap}}}{\mathrm{BO}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BO}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BO\_\_J\_ti\_rap}} - v_{\mathrm{BO\_\_J\_slow\_rap}}}{\mathrm{BO}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BO}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BO\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{BO\_\_J\_out\_pl\_rap\_m}}}{\mathrm{BO}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{BO}_{\mathrm{\_Cslow\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{BO\_\_J\_slow\_rap}}}{\mathrm{BO}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GO}_{\mathrm{\_Cpl\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GO\_\_J\_in\_ar\_pl\_rap}} - v_{\mathrm{GO\_\_J\_out\_pl\_rap}} - v_{\mathrm{GO\_\_J\_ti\_rap}}}{\mathrm{GO}_{\mathrm{\_Vpl\_rap}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GO}_{\mathrm{\_Cti\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GO\_\_J\_ti\_rap}} - v_{\mathrm{GO\_\_J\_slow\_rap}}}{\mathrm{GO}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GO}_{\mathrm{\_Cpl\_rap\_m}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GO\_\_J\_in\_ar\_pl\_rap\_m}} - v_{\mathrm{GO\_\_J\_out\_pl\_rap\_m}}}{\mathrm{GO}_{\mathrm{\_Vpl\_rap\_m}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{GO}_{\mathrm{\_Cslow\_rap}}}{\mathrm{d} t} &= \frac{v_{\mathrm{GO\_\_J\_slow\_rap}}}{\mathrm{GO}_{\mathrm{\_Vti}}} \\[1ex]
\frac{\mathrm{d} \,\mathrm{IVDOSE}_{\mathrm{rap}}}{\mathrm{d} t} &= -v_{\mathrm{J\_iv\_rap}} \cdot \mathrm{Mr}_{\mathrm{rap}} + \mathrm{Ri}_{\mathrm{rap}} \qquad \text{(rate rule)} \\[1ex]
\frac{\mathrm{d} \,\mathrm{PODOSE}_{\mathrm{rap}}}{\mathrm{d} t} &= -\mathopen{}\left(v_{\mathrm{GU\_\_J\_po\_rap}} + v_{\mathrm{GU\_\_J\_trs\_st\_rap}}\right) \cdot \mathrm{Mr}_{\mathrm{rap}} \qquad \text{(rate rule)}
\end{aligned}
$$
