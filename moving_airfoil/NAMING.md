# Run naming convention (adopted 2026-12-13)

`<motion><input><main parameter>[-x<pivot>][-a<amplitude>][-<variant>]`, one folder per Reynolds number
(`re1000/`, ...). Where Reynolds numbers are mixed, prefix the Re: `Re1000:HS0.01`.

| part | code | meaning |
|---|---|---|
| motion | `H` | plunge (heave) |
| | `P` | pitch |
| input | `R<T_p>` | smootherstep ramp of duration T_p |
| | `S<tau>` | rate step, switch-on time tau (hold T_r = 0.5 default; otherwise `-Tr<value>`) |
| | `K<k>` | sinusoid of reduced frequency k |
| pivot (pitch only) | `-x50`, `-x25` | pivot at 50 % / 25 % chord from the leading edge |
| amplitude | `-a<deg>` | only when not the default 0.5 deg |
| variant | `-dt2` | time step halved |
| | `-E1120`, `-W2` | other mesh |
| | `-R100` | other domain radius |

Defaults: amplitude 0.5 deg, motion start t0 = 0.1, the Re's production mesh. Twins get no special tag: a pitch run
and its plunge twin are written side by side, e.g. `PS0.01-x50 / HS0.01`. Odd cases that do not fit are named ad hoc.

## Re 500 mapping (folders on disk keep their old names; scripts and commits point at them)

| old id | new id | folder |
|---|---|---|
| ramps T_p 0.05 ... 1 | `HR0.05`, `HR0.1`, `HR0.2`, `HR0.5`, `HR1` | `matrix/plunge_da0.5_Tp*`, `matrix_cfdtest/plunge_da0.5_Tp1` |
| R5, R10, R20 | `HS0.005`, `HS0.01`, `HS0.02` | `ratestep/rs_da0.5_tau*` |
| P1 | `PR1-x50` | `pitch/pitch_mid_da0.5_Tp1` |
| P3 | `PS0.01-x50` | `pitch/pitch_mid_rs_da0.5_tau0.01` |
| P4 | `PR1-x25` | `pitch/pitch_qc_da0.5_Tp1` |
| V-k2 | `PK2-x50` | `pitch/pitch_mid_sin_k2` |
| L1 | `PR1-x50-a1` | `pitch/pitch_mid_da1_Tp1_L1` |
| TW1 | `HR1` (on P1's schedule) | `matrix_cfdtest/plunge_da0.5_Tp1` |
| T-P3, M-P3, P1-h | `PS0.01-x50-dt2`, `PS0.01-x50-E1120`, `PR1-x50-dt2` | `pitch/pitch_mid_rs_da0.5_tau0.01_{dt2.5e-5,E1120}`, `pitch/pitch_mid_da0.5_Tp1_dthalf` |
| TW1-h | `HR1-dt2` | `matrix/plunge_da0.5_Tp1_dthalf` |
