---
name: beach-simulator-guide
description: Explain BEACH concepts, workflows, algorithms, configuration, outputs, and Python analysis from the bundled SPEC, user guide, config docs, and API references, and draft method descriptions for papers, reports, README, or presentations. Use when the user asks to learn BEACH, wants a tutorial, conceptual explanation, or path through the simulator documentation, or needs a summary of BEACH's numerical methods, assumptions, and model limitations (「BEACH の使い方を教えて」「何から読めばよいか」「仕組みを説明して」「BEACH の手法を説明して」「論文の手法の節を書いて」).
---

## Source Map

Prefer bundled references because ordinary users may only have a pip install plus this plugin:

- `../../references/README.md`: quick start, commands, Python examples.
- `../../references/SPEC.md`: source-of-truth behavior, current simulator scope and runtime contracts, batch loop, physical models, outputs, resume.
- `../../references/agent-user-guide.md`: user-oriented workflow.
- `../../references/config_workflow.md`: `beachx config init` / `diff`, `beachx lint`, schema directive.
- `../../references/fortran_parameter_file.md`: final `beach.toml` keys, including periodic2, local reservoir,
  scalar barrier, closed-photoelectron, and Zhao outer-sheath closure settings.
- `../../references/python_postprocess_api.md`: `Beach` facade and analysis functions.
- `../../references/fortran_fmm_core.md`: FMM core details.

Use `../../docs/simulator-context.md` and `../../docs/usage-workflows.md` as compact guides. Use repo root docs only when the full checkout is available and may be newer.

## Model Scope

Take the model scope from `../../references/SPEC.md` §2: insulator accumulation is the default surface model, and
floating conductors, secondary electron emission on absorption, photoemission, and the outer-sheath closures are
implemented. Do not describe a model that section lists as not implemented (surface conduction or diffusion,
dielectric polarization, reflection or general collision models) as available.

Explain `zhao_stationary` and `fixed_reservoir` (`sheath.closure="zero_current"` /
`"fixed_reservoir"`), optionally with `outflow_refresh_batches`, as the implemented
reduced outer-sheath closures. Distinguish them from
full-VDF, 1D PIC, time-dependent outer-sheath solvers, and external particle
transport, which remain outside the BEACH runtime scope. Discuss removed models
only as historical context when the user explicitly asks about an old configuration
or output.

In text for a paper or report, distinguish documented behavior from inference, and do not claim validation beyond
the documented examples or the evidence the user provides.
