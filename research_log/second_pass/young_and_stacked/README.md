# Young and stacked-Pieri second pass

The completed main results are:

- `gl5_plateau_family.md`: a fully proved GL_5 family improves the normalized
  quadratic K_{2;5} surplus coefficient from the GL_3 optimum 16 to 128/9.
  It does not improve the quadratic order or create a negative gate.
- `higher_plateau_asymptotic.md`: a geometric complex controls the actual
  fixed-five response for GL_(2k+1) plateau Pieri spaces. Their quadratic
  surplus coefficient tends to 4π as k grows, improving 128/9. The limit
  is iterated and the order remains quadratic.
- `area6_exact_family.md`: an actual-map certificate for 223 fixed natural
  multiplicity maps gives the exact response of every stacked
  S_(3,2)->S_(3,3) tester. The optimal leading ratio for this infinite family
  is 31250/39197, below the existing obstruction. A uniform positive margin
  at ratio 1 is proved.

`selfdual_shape_optimality.md` proves equal-gap optimality among regular
self-dual slope profiles via a Laplace expectation and AM–GM.
`plateau_joint_regimes.md` records the exact growing-dimension response and
proves the reverse iterated quadratic limit is also 4π; it does not claim
uniformity over arbitrary simultaneous limits. Its independent review is
pending.

`stacked_pieri_method.md` records the broader rectangular/nonrectangular
construction, character upper bounds, calibration, and unsuccessful routes.
These bounds are not called exact unless backed by a separate actual-map
certificate. `area6_weight_certificate.json` is the completed all-size
certificate; `area6_weight_partial.json` is its running reconstruction log.

Main reproduction commands, from the repository root:

    python research_log/second_pass/young_and_stacked/gl5_plateau_check.py
    python research_log/second_pass/young_and_stacked/higher_plateau_check.py
    python research_log/second_pass/young_and_stacked/area6_weight_certificate.py
    python research_log/second_pass/young_and_stacked/area6_polynomial.py

The area6 certificate command takes approximately 50 seconds on this host. All scripts
use only the Python standard library. Polynomial degree bounds, natural
functor decomposition, and characteristic-zero scope are explained in the
proof notes; finite computations are not used to extrapolate generic ranks.
