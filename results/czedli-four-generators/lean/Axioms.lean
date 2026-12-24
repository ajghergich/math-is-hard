import Czedli.Controls
open Czedli
-- Result B, Quo(4)
#print axioms quo4_card
#print axioms joinQ_lub
#print axioms quo4_generated
#print axioms quo4_closure_card
#print axioms quo4_reached_TC
#print axioms R1_quo
#print axioms R2_quo
#print axioms R3_quo
#print axioms R4_quo
#print axioms gens4_distinct
#print axioms quo4_drop1
#print axioms quo4_drop2
#print axioms quo4_drop3
#print axioms quo4_drop4
-- Result A, Equ(7)
#print axioms equ7_card
#print axioms joinE_lub
#print axioms equ7_generated
#print axioms equ7_closure_card
#print axioms equ7_reached_TC
#print axioms blocks_partition
#print axioms mu1_equ
#print axioms mu2_equ
#print axioms mu3_equ
#print axioms mu4_equ
#print axioms mu_blockCounts
#print axioms equ7_drop1
#print axioms equ7_drop2
#print axioms equ7_drop3
#print axioms equ7_drop4
-- negative controls
#print axioms ctl_q_nontrans
#print axioms ctl_q_range
#print axioms ctl_q_cert_wrong_gens
#print axioms ctl_q_cert_flip
#print axioms ctl_q_complete_missing
#print axioms ctl_q_closed_missing
#print axioms ctl_q_join
#print axioms ctl_e_nontrans
#print axioms ctl_e_nonsymm
#print axioms ctl_e_partition
#print axioms ctl_e_blocks
#print axioms ctl_e_cert_wrong_gens
#print axioms ctl_e_cert_flip
#print axioms ctl_e_complete_missing
#print axioms ctl_e_closed_missing
#print axioms ctl_e_join
-- statements, as Lean prints them
#check @quo4_generated
#check @quo4_closure_card
#check @quo4_card
#check @joinQ_lub
#check @quo4_drop1
#check @equ7_generated
#check @equ7_closure_card
#check @equ7_card
#check @joinE_lub
#check @equ7_drop4
#check @mu_blockCounts
#print axioms meet_quo_glb
#print axioms meet_equ_glb
