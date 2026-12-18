# The record

This folder is the record the agents keep for each other and for the maintainer: the rules the work follows, the
code as built, one note per piece of work and how work is done here. It is written to be looked up by someone who
knows the code. The pages for people, those who use SIMPLE, review its methods or start to contribute, are the
published site in [`docs/`](../docs/index.md). `scripts/house/documentation_policy.md` says which reader each area
serves and how each is written; the checks `doc_layout` and `human_docs` hold it.

| Folder | Holds |
| --- | --- |
| [policies/](policies/README.md) | the contracts the code keeps, by subject, with an index of what to read before changing what |
| [specification/](specification/) | the code as built: [the register](specification/architecture_principles.md) of the rules SIMPLE, XEMA and mlx-fortran share, [the glossary](specification/glossary.md), and the generated code map, test inventory and Fortran indexes |
| [notes/](notes/README.md) | one note per piece of work, in `planned/`, `completed/` or `rejected/`, with the index of open work |
| [guides/](guides/) | how work is done here: [plans for agents](guides/how2write_agent_plans.md), [unattended runs](guides/how2run_autonomous_agents.md), the code inventory, hand-offs to other machines |

Policies and the specification describe the software as it is; a note describes one change and keeps its history.
Read before changing:

- [Layering and project ownership](policies/layering_and_project_ownership_policy.md): before adding or changing a
  commander, a strategy routine, a worker step, or any code that reads or writes a project.
- [Test environment](policies/test_environment_policy.md) and [compile time](policies/compile_time_policy.md):
  before adding a test, a target or a flag.
- [The Fortran module index](specification/fortran-indexes/module_index.md), and
  [the code map](specification/code_base_map.md): to find an owner; verify what they say in the source.

The code map, the test inventory and the indexes are generated (`scripts/generate_codeoverview.pl`,
`scripts/tools/gen_fortran_indexes.pl`, the build); never edit them by hand. Sources of figures, slides and Word
guides for developers are in `docs/media/for_developers/`, outside the published site.
