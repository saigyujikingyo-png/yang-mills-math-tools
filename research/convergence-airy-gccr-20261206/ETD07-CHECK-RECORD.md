# ETD07 executed checks and source scope

Proof: ETD07-FIVE-TRIGGERS.md (cbc63529e95ab54a9a7903a07b11415dc14a6093).
The local scripts ran without Python optimization, OPENBLAS_NUM_THREADS=1 for matrix tests. The archive linked in chat contains original script bytes and stdout. The stand-alone scalar/etd07_cycle_certificate.py is a shortened reproducer of the same integer-count and Fraction gate; distinguish its source from the longer local exploration script.

Actual outputs:
```
C1 exact sphere tensor vs paired SO4 wire expansion 64
C2 exact finite positive parity subset controls 1920
C3 exact signed graph domination, parity trace and cycle removal 256
C4 exact common even-path multiplication checks 128
C5 one-sided SO4 defect identities 1024 max error 1.1102230246251565e-15 exact correlated good-event bounds 64
actual tree-frame edge identities 480 max edge error 1.887379141862766e-15 max eigenvalue identity error 1.4210854715202004e-14 max tree defect 1.680833615587901e-15
illustrative raw finite-energy log10 eta -3859.7824207579006 delta 0.0009292947797903145 beta 2.3 V 128
first nonzero counts: [(4, 1), (6, 24), (8, 618), (10, 15348), (12, 367461), (14, 8878812), (16, 215789352)]
0.164 tanh upper 0.16254533321845094 S0 0.000649316508082455 S3 0.06382280845138424 r 0.06822117240346154 b 2.166091082954641e-05 p 2.166044164465142e-05 pass True
0.165 tanh upper 0.16351875368367247 S0 0.0007517255821486883 S3 0.06690290113665424 r 0.07175763730258379 b 2.6513833373969722e-05 p 2.6513130409247828e-05 pass False
```

Local file SHA256:
```
32b98a9762b9ff94ef456ea24cadf15cf81068b9b184d76c1b872b380cbe41f6  cycle_bound.py
29706b7c15e164370ad92815cea38c6da4b998bfecc45854ae30ac3762eac94a  finite_checks.py
8024ba31efab4497a6ae9349482400d86d377b76f2881bc0f8696e4240e2c8c2  frame_tree_checks.py
7cfc6708a3925c799f1154ab156bd5248282b72a4ff70adfb615c5cf954eb3b6  cycle_bound.log
4797f929d96ab7585434583a3eb77b9e388c68bb9086982318a2c627f2c2ff9d  finite_checks.log
ce462dd37fb78bac238cccab94c8f6b1a9bf721424d06b027b4bf4583fbbcfd7  frame_tree_checks.log
```

No external independent review or Lean kernel run. C1 is exact rational tensor arithmetic; C2/C4 finite reference analogs, not actual Wilson numerical integration; C3 exact graph partition sums; C5 floating matrix diagnostics and exact conditional product analog. The b certificate is an actual original-Wilson finite-box sufficient estimate under the proved graph and transfer hypotheses, not a measurement. Five targeted retrieval loops, not five external agents. Source reading scopes and unpaid physical hypotheses in the proof packet.
