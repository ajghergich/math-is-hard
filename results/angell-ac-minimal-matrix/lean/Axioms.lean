import AngellAC

open AngellAC

-- Finished results: expect at most propext, Classical.choice, Quot.sound.
#print axioms claimS_upper
#print axioms claimM_upper
#print axioms claimM_upperP
#print axioms n7_not_adjunctive
#print axioms nc_adjunctive
#print axioms characterizes_of_P
#print axioms claimM_lower_of_finitary
#print axioms tables_wf
#print axioms maps_wf
#print axioms AngFC_matches_spec
#print axioms eval_hom
#print axioms entails1_of_strict
#print axioms entails_of_strict
#print axioms entails1_of_section
#print axioms entails_of_section
#print axioms entails1_of_or_split
#print axioms entails_of_and_split
#print axioms entails1_iff_entails
#print axioms pi1_hom
#print axioms pi2_hom
#print axioms iota1_hom
#print axioms iota2_hom
#print axioms j1_hom
#print axioms j2_hom
#print axioms p1_hom
#print axioms p2_hom
#print axioms h_hom
#print axioms iota1_strict
#print axioms iota2_strict
#print axioms j1_strict
#print axioms j2_strict
#print axioms h_strict
#print axioms h_s
#print axioms N7_des_split
#print axioms AngFC_des_split
#print axioms NC_des_meet_closed
#print axioms adjCounter_facts
#print axioms N7_iff_inter
#print axioms FC_iff_inter
#print axioms FC_iff_NC
#print axioms FC_iff_NC1
#print axioms NC_iff_inter
#print axioms FDE_des_join_closed
#print axioms orCounter_facts
#print axioms fde_not_characterizes
#print axioms N7_not_characterizes_consequence
-- Check both lower bounds and the version for arbitrary premise sets.
#print axioms claimS_lower
#print axioms claimM_lower
#print axioms claimM_lowerP

-- Check the exact types independently of the names in the axiom report.
example : ClaimS_lower := claimS_lower
example : ClaimM_lower := claimM_lower
example : ClaimM_lowerP := claimM_lowerP
