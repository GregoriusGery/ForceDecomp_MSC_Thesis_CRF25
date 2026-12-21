# Unstructured mesh family (V7)

Unstructured meshes built in STAR-CCM+ 20.06 for the vortex-shedding cylinder (D = L_ref = 0.01 m). The 2D family has four levels; **all production results in this repository use the medium level**. The mesh-study log at the bottom records how the family was developed and verified.

## Files

- `mesh_2D_VSC_7_med.ccm`: 2D medium mesh, 223,936 cells.
- `mesh_3D_v1_med.ccm`: 3D medium mesh, 14,314,734 cells (about 1.9 GB). Too large for GitHub, so it is archived on Zenodo: [10.5281/zenodo.25500346](https://doi.org/10.5281/zenodo.25500346). Download it into this folder to run the 3D case.

Settings for all levels are in `mesh_settings.yml`.

## Final 2D family (V7, quad cells, wide domain with pressure-outlet sides)

| Level | Cells | BOI 1 (% of L_ref) | Curvature (pts per circle) | dt Re 140 (s) | dt Re 5000 (s) |
|---|---|---|---|---|---|
| Coarse | 60,504 | 10 | 90 | 5.0e-3 | 1.212e-4 |
| **Medium (production)** | **223,936** | **5** | **180** | **2.5e-3** | **6.06e-5** |
| Fine | 851,737 | 2.5 | 360 | 1.25e-3 | 3.03e-5 |
| Extra-fine (Re 140 only) | 3,252,608 | 1.25 | 720 | 6.25e-4 | not run |

The time step is halved with every refinement, so the Courant number is constant across levels.

## 3D mesh v1

The V7 medium 2D section, swept over a span of pi*D with a directed mesh (dz = 0.05D, 63 layers). Spanwise faces are periodic (set in the mesh), and prism layers are on the cylinder only.

## Mesh sensitivity

| Case | Quantity | Order p | Extrapolated | GCI fine | GCI medium |
|---|---|---|---|---|---|
| 2D Re 140 | Cd | 1.78 | 1.3135 | 0.104 % | 0.34 % |
| 2D Re 140 | Shedding frequency | 1.79 | 3.9728 Hz (St 0.1809) | 0.30 % | 0.99 % |
| 2D Re 5000 | Cd | 2.17 | 1.6824 | 0.69 % | 2.99 % |
| 2D Re 5000 | Shedding frequency | oscillatory | not extrapolated | 1.97 % (conservative, p = 2, Fs = 3) | n/a |

- Re 140: medium versus extra-fine differs by -0.36 % in Cd and -0.61 % in shedding frequency. Extra-fine St 0.1806 sits within the experimental fits (0.1799 to 0.1809) and Qu et al. (0.181); Cd 1.3146 is 0.9 % above Qu et al. (1.303).
- Re 5000: shedding frequency 185.1 +/- 3.7 Hz (St 0.236 +/- 0.005). Cd is 68 % and St 12 % above experiment and the 3D IDDES of du Plessis et al. (2025). This is a known 2D artefact, so the 2D Re 5000 case is a converged test bed and not a validation case.
- Re 140 is a laminar flow, but every case is run with the SST k-omega turbulence model on (pseudo-laminar), so the log labels "laminar" describe the flow regime, not the model.
- Grid Convergence Index method: Celik et al. (2008). The script is `postprocessing/matlab/GCI_cylinder.m`.

## Mesh-study log

Full log of the mesh development and verification (Parts A to E). Parts A to C are earlier mesh versions, kept for the record. Part D is the final family.

<details>
<summary>Show the full log</summary>

```text
==========================================================================================
 VORTEX-SHEDDING CYLINDER - MESH STUDY LOG
 by Gregorius Gery Gavindra
 D = L_ref = 0.01 m | Re 140: U = 0.2196 m/s | Re 5000: U = 7.844 m/s | STAR-CCM+ 20.06
 St = f * D / U.
 "R" = (fine-medium)/(medium-coarse): 0<R<1 monotonic, R<0 oscillatory, R>1 divergent.
 
 --- REFERENCES USED ---
Re 140 : Qu et al. 2013 (interp.) Cd 1.303, St 0.181, Cl' 0.328; St fits: Roshko 1954,
         Williamson 1988, Fey, Koenig & Eckelmann 1998 (coefficients to be verified).
Re 5000: exp. Cd ~1.0, St ~0.21 (Roshko, Williamson, Norberg 2003);
         du Plessis et al. 2025 (3D IDDES) Cd 0.9971, St 0.2085.
GCI    : Celik et al. 2008 (Fs = 1.25 monotonic 3 grids; p = 2, Fs = 3 conservative).
IDDES dt / regions: Spalart & Streett 2001; Mockett et al. 2007.
==========================================================================================

------------------------------------------------------------------------------------------
 PART A - 2D, Re 140 (laminar)  : mesh-strategy development
------------------------------------------------------------------------------------------
A1. Wide domain, nested BOI 1/2/3 (% of L_ref), surface GR 1.1, max size 1000 %
    mesh     cells     BOI (1,2,3)      Cd   f
    coarse    55,048   8 / 20 / 50      -    -
    medium   192,361   4 / 10 / 25      -    -
    fine     695,689   2 /  5 / 12.5    -    -
    Result: - medium and fine too close
			- suspected cause = BL ("prism") trick.

A2. Wide domain, min size 0.1 %, BL trick capped at 0.5D, 3 BOI volumes each 2.5x the previous
    mesh     cells       BOI_1   Cd        f (Hz)
    coarse     120,202   8       1.31622   3.92862
    medium     458,607   4       1.31850   3.95003
    fine     1,807,968   2       -         -          (not run)
    fine     1,215,575   2.5     1.32001   3.96378    (ratio not constant -> not used for GCI)

A3. As A2, BOI sizes 2x the previous
    mesh     cells       BOI_1   Cd
    coarse     142,537   8       1.31591
    medium     552,009   4       1.31892
    fine     2,188,138   2       1.31985
    Result: - monotonic (R = 0.31, p = 1.75)
			- extrapolated Cd = 1.3202.

A4. As A3 + constant CFL (dt 0.005 / 0.0025 / 0.00125 s) + surface curvature scaled with level
    mesh     cells       BOI_1  curv   dt       Cd        f (Hz)
    coarse     140,750   8      36     0.005    1.31010   3.8712
    medium     552,009   4      72     0.0025   1.31892   3.9491
    fine     2,188,167   2      144    0.00125  1.32033   3.97175
    Result: - monotonic for Cd and f
            - Cd: p = 2.69, extrapolated 1.3206, GCI_fine = 0.025 %
            - f : p = 1.81, extrapolated 3.9809 Hz, GCI_fine = 0.29 %

A5. Cell-type comparison (new BOI zone shape, A4-medium settings)
    mesh       cells       wall time   Cd        f (Hz)
    triangle   1,139,502   00:56:06    1.32124   3.9599
    quad         539,554   00:47:26    1.31811   3.9492
    poly         671,372   01:07:02    1.31711   3.9566
    Result: - quad ~ poly, triangle rejected (Cd amplitude +76 %, cycle-to-cycle f scatter 15.8 mHz vs ~0.1-0.2 mHz for quad/poly).
			- Quad chosen.

A6. Domain / side-BC test (quad)
    case                cells     wall time   Cd vs wide_out   St vs wide_out   Cl' vs wide_out
    quad_small_outlet   424,475   00:19:53    +1.10 %          +0.50 %          +2.61 %
    quad_wide_outlet    539,554   00:35:04    reference
    wide + symmetry sides         -           +0.31 %
    Result: wide domain with pressure-outlet sides adopted.

------------------------------------------------------------------------------------------
 PART B - 2D, Re 5000 (SST k-omega URANS) : first attempts
------------------------------------------------------------------------------------------
B1. Domain / side-BC test at Re 5000 (vs wide_out)
    small (symmetry)   Cd +4.97 %  f +2.83 %
    small_out          Cd +2.75 %  f +1.45 %
    wide (symmetry)    Cd +0.47 %  f +0.31 %
    Note: wide runs show mean Cl ~ +0.034 (possible mesh asymmetry) -> unresolved!

B2. Quad mesh V4, symmetry sides
    mesh     cells       BOI_1  curv  dt        wall time   Cd        f (Hz)
    coarse     140,342   8      36    1.212e-4  00:46:24    1.45332   163.9095
    medium     552,009   4      72    6.06e-5   03:07:53    1.50977   168.0817
    fine     2,035,738   2      144   3.03e-5   23:26:48    1.71053   234.6296 [suspicious result!]
    Result: - DIVERGENT, not just non-monotonic (R = 3.6 for Cd).
			- Extrapolation (Cd 1.78, St 0.304) -> meaningless!

B3. Quad mesh V4, pressure-outlet sides
    mesh     cells       BOI_1  curv  dt        wall time   Cd        f (Hz)
    coarse     140,342   8      36    1.212e-4  00:48:12    1.44903   163.6946
    medium     539,554   4      72    6.06e-5   02:20:03    1.50327   167.6299
    fine     2,035,738   2      144   3.03e-5   23:16:17    1.69661   182.5705
    Result: DIVERGENT (R = 3.6 Cd, 3.8 f). Extrapolation (Cd 1.769, St 0.239) meaningless.
    Diagnosis: - Cd at Re 5000 follows cylinder SURFACE CURVATURE resolution, not BOI
               - 36/72 pts per circle too coarse.

------------------------------------------------------------------------------------------
 PART C - Mesh version 5 / 6 (both Re)
------------------------------------------------------------------------------------------
V5: - improved BOI zones (focused, not nested)
	- near-core layer AR has no effect on the surface
    - surface-curvature refinement improves cells near the cylinder a lot
	- surface GR 1.2
    - pressure-outlet sides

C1. V5, Re 5000
    mesh     cells       BOI_1  curv  dt        wall time      Cd        f (Hz)
    coarse     132,104   8      72    1.212e-4  (64)  00:36:45  1.48833   161.6579
    medium     499,808   4      144   6.06e-5   (64)  02:55:06  1.67894   186.8022
    fine     1,959,070   2      288   3.03e-5   (128) 22:46:07  1.66150   191.7765
    Result: - Cd oscillatory (R = -0.09)
			- coarse outside asymptotic range (72 pts too coarse for separation)
			- medium-fine Cd gap 1.05 % ~ averaging noise.
			- f monotonic.

C2. V5, Re 140
    mesh     cells       BOI_1  curv  dt        wall time      Cd        f (Hz)
    coarse     132,104   8      72    5.0e-3    (64)  00:12:04  1.30701   3.8818
    medium     499,808   4      144   2.5e-3    (64)  00:24:49  1.31691   3.9497
    fine     1,959,070   2      288   1.25e-3   (128) 03:47:27  1.31630   3.9635
    Result: - Cd oscillatory (R = -0.06; medium-fine gap 0.046 % ~ averaging noise).
            - f monotonic, p = 2.41, extrapolated 3.9668 Hz, GCI_fine = 0.10 %.

C3. V5 + BL growth rate 1.2, Re 140   [CHECK: curvature column also doubled (144/288/576) -
                                       two parameters changed at once; Re 5000 block empty]
    mesh     cells       BOI_1  curv  dt        wall time      Cd        f (Hz)
    coarse     131,690   8      144   5.0e-3    (64)  00:10:06  1.30773   3.8932
    medium     505,620   4      288   2.5e-3    (64)  00:27:33  1.31051   3.9522
    fine     1,991,190   2      576   1.25e-3   (128) 04:21:12  1.31428   3.9655
    Result: - Cd DIVERGENT (R = 1.36)
			- f monotonic, p = 2.23, extrapolated 3.9692 Hz.

C4. Version 6 = V5 with surface curvature one step lower at all levels, Re 140
    mesh     cells       BOI_1  curv  dt        wall time      Cd        f (Hz)
    coarse     129,160   8      36    5.0e-3    (64)  00:12:17  1.31196   3.8705
    medium     503,482   4      72    2.5e-3    (64)  00:47:30  1.31569   3.9490
    fine     1,975,561   2      144   1.25e-3   (128) 04:40:52  1.31416   3.9656
    Result: - Cd oscillatory (R = -0.41)
			- f monotonic, p = 2.29, extrapolated 3.970 Hz.

------------------------------------------------------------------------------------------
 PART D - Mesh version 7 (boxy BOI)  <<< FINAL 2D FAMILY
------------------------------------------------------------------------------------------
D1. V7, Re 140
    mesh        cells       BOI_1  curv  dt        wall time       Cd        f (Hz)
    coarse         60,504   10     90    5.0e-3    (64)  00:10:05  1.30199   3.8721
    medium        223,936   5      180   2.5e-3    (64)  00:33:51  1.30988   3.9415
    fine          851,737   2.5    360   1.25e-3   (128) 02:01:16  1.31237   3.9633
    extra-fine  3,252,608   1.25   720   6.25e-4   (128) 15:23:52  1.31464   3.96575
    Results (3 grids c/m/f): 
		- monotonic for both, R = 0.32 / 0.31
        - Cd: p = 1.78, extrapolated 1.3135, GCI_fine 0.104 %, GCI_medium 0.34 %
        - f : p = 1.79, extrapolated 3.9728 Hz (St 0.1809), GCI_fine 0.30 %, GCI_medium 0.99 %
    4th-grid check (extra-fine):
        Cd: +0.115 % above 3-grid prediction; m/f/xf triplet anomalous (p = 0.14)
            -> conservative GCI (p = 2, Fs = 3) on fine/extra-fine = 0.18 %
        f : -0.107 % vs prediction; m/f/xf triplet p = 3.29, extrapolated 3.9661 Hz (St 0.1806)
        -> Suspected cause of Cd drift: prism layer not refined systematically.
    Medium (production) vs extra-fine: Cd -0.36 %, f -0.61 %.
    Validation: St 0.1806 vs exp. fits 0.1799-0.1809 (Roshko, Williamson, Fey et al.), Qu 0.181;
                Cd 1.3146 vs Qu et al. (2013) 1.303 (+0.9 %).
    DECISION: medium mesh for Re 140 production.

D2. V7, Re 5000
    mesh     cells     BOI_1  curv  dt          wall time       Cd        f (Hz)
    coarse    60,504   10     90    1.212e-4  	(64)  00:27:58  1.52040   164.2779
    medium   223,936   5      180   6.06e-5     (64)  01:31:51  1.64317   188.4938
    fine     851,737   2.5    360   3.03e-5  	(128) 09:51:04  1.67320   185.0803
    Results: - Cd monotonic (R = 0.24, p = 2.17), extrapolated 1.6824, GCI_fine 0.69 %, GCI_medium 2.99 %.
             - f oscillatory (medium +1.8 % above fine, ~80x averaging noise -> real);
             - conservative GCI (p = 2, Fs = 3) 1.97 % -> f = 185.1 +/- 3.7 Hz, St 0.236 +/- 0.005.
    vs experiment / 3D: Cd +68 % (exp ~1.0, du Plessis 2025 IDDES 0.9971),
                        St +12 % (exp ~0.21, du Plessis 0.2085) -> known 2D artefact.
    DECISION: medium mesh for 2D Re 5000; case = converged 2D test bed, not validation.

D3. Temporal study, 2D Re 5000 (planned; f_shed = 165 Hz from wide_out run)
    steps/cycle 200 / 100 / 50 -> dt 3.03e-5 / 6.06e-5 / 1.212e-4 s (r = 2 exactly)
    Judge exergy terms vs Richardson value, scaled by drag power D*U, average over whole cycles.
    Results: -

------------------------------------------------------------------------------------------
 PART E - 3D CYLINDER, Re 5000
------------------------------------------------------------------------------------------
Approach: 
	- go straight to the turbulent case. 
	- IDDES time step from Spalart & Streett (2001):
		dt = dx_0 / U_max,  dx_0 = BOI_1 size of the extruded section, U_max ~ 1.5 U = 11.8 m/s
		-> dx_0 = 0.5 mm (V7 medium BOI_1 = 5 %) gives dt = 4.2e-5 s (CFL ~1 in the focus region)
    Check after first steps: Convective Courant number ~1 in shear layers / near wake.

E1. Mesh v1: V7-medium 2D section, directed-mesh sweep over span pi*D, dz = 0.05D (63 layers)
    cells: 14,314,734 | periodic spanwise faces (set in the mesh) | prisms only on cylinder
    Span pi*D: minimum from LES literature at Re 3900; 
	check spanwise two-point correlation?

E2. Steady RANS trial (SST k-omega, 5000 iterations)
    - Cl decays to exactly 0 by ~1500 it., Cd ~ 0.75 flat: converged to a SYMMETRIC STEADY wake
      (shedding suppressed), not a physical result (exp. Cd ~ 1.0).
    - Residuals still falling slowly (continuity overlaps energy, ~5e-5 at 5000 it.).
    - As an IDDES start it would waste IDDES time waiting for shedding to begin (symmetric mesh).
    DECISION: no steady stage. URANS -> IDDES staged run.

E3. Staged setup (simSetup_v8_3D_stage.java)
    URANS : dt 6.06e-5 s, 0 -> 0.2 s (~33 cycles), innerIter: 5
    IDDES : dt 4.2e-5 s, 0.2 -> 1.2 s, washout 0.15 s (averaging from 0.35 s), innerIter: 5, coupled CFL 50, Hybrid-BCD
	Results:
	- total wall time 134:42:50
	- all force decomposition holds
```

</details>
