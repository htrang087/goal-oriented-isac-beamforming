# Original source of each formula in main.pdf
Equation numbers refer to the current PDF. Z = Zhao et al. 2024 (IEEE WCL), L = X. Liu et al. 2020 (IEEE TSP).

| Formula | Content | Source |
|---|---|---|
| (1), (2) | transmit signal, covariance | L eqs. (1), (6); used in Z eqs. (1), (4) |
| (3) | SINR | L eq. (21); used in Z eq. (7) |
| (4), (5) | echo, FIM | Slepian 1954, Bekkerman and Tabrikian 2006; used in Z eqs. (8), (9), (12) |
| (6) | CRB | Rao 1945, Kay 1993; used in Z eqs. (10), (11) |
| text before (7) | angular requirement from position error and range | small-angle geometry, D tan(delta) = D delta; requirements in the simulations are assumed |
| (7b) | equal power per antenna | Stoica et al. 2007 eq. (6); L eq. (7), Z eq. (13a) |
| (7), (8) | min-max CRB problem | Z eqs. (13), (14) for equal requirements; the requirements are new |
| (9) | epigraph form | Boyd Sec. 4.1.3, applied to (8) |
| (10) | lifted SINR | Bengtsson and Ottersten 1999; L eq. (30e), Z eq. (16e) |
| (11) | residual covariance | L eq. (32b); missing in Z eq. (16) |
| (12), (15) | lifted problem, SDP | assembled from (9)-(11), (14); relaxation: Luo et al. 2010 |
| (13) | variational form of the CRB | proved in the text (completing the square) |
| (14) | Schur-complement LMI | Albert 1969, Boyd App. A.5.5; for CRBs: Zhu 2023, Perera 2026 |
| (16) | beamformer recovery | L eqs. (33), (34); Z eqs. (17), (18) |
| (17), (18) | bounds and worst-case loss | second inequality: Z Lemma 1; rest new, Proposition 2 |
| (19)-(21) | prices | new, Proposition 3 |
| (22) | certificate | new, Proposition 4 |
| (23)-(25) | inactive requirement, critical ratio | new, Proposition 5 and Corollary 1 |
| (26) | beampattern | Stoica et al. 2007 eq. (4); L eq. (10) |
