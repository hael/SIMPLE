The texts SIMPLE, XEMA and mlx-fortran carry word for word, read by the check `instructions`. A `block` stands under
its heading in each repository's AGENTS.md, between the same two marks; a `file` is the whole of the file it names.
Change a text here, in SIMPLE, stamp and copy the folder, and run `scripts/house/check.py instructions --write` in
each repository.

<!-- house:file CLAUDE.md -->
The instructions are in AGENTS.md, for every agent and every developer, and imported here.
Edit AGENTS.md, never this file.

@AGENTS.md
<!-- house:end -->

<!-- house:file .github/copilot-instructions.md -->
# Copilot instructions

The instructions of this repository are in `AGENTS.md`, for every agent and every developer. Read it before
editing anything, then the narrowest skill it routes to in `.github/skills/`; `.github/instructions/` names
the guide of the folder you edit. Edit `AGENTS.md`, never this file.
<!-- house:end -->

<!-- house:block Where the decisions are -->
These instructions bind every agent and every developer. `CLAUDE.md` and `.github/copilot-instructions.md`
only point here. The passages between `house` marks, like this one, are the same in SIMPLE, XEMA and
mlx-fortran: their text is in `scripts/house/agents_blocks.md`, SIMPLE holds the master copy, and the static
gate fails on an edit made here.

A policy states the contract the code keeps, this file states how work is done, and a skill is the summary
for a kind of task. Where a skill differs from the other two, they hold, and the difference is a defect to
fix first. Where a document differs from the code, find out which is wrong before you change either.

The documentation has two areas, one per reader (`scripts/house/documentation_policy.md`). `AI_notes/` is the
record the agents keep for each other and the maintainer: `policies/` (the contracts, indexed in its `README.md`),
`specification/` (the code as built: `architecture_principles.md`, the register of the rules the three share; the
glossary; the generated code map), `notes/` (one note per piece of work, in `planned/`, `completed/` or `rejected/`)
and `guides/` (how work is done here). Work that needs a design before code gets one living note with the contract,
the plan, the review findings and the validation criteria. `docs/` holds the pages for people who use the code,
review its method or start to contribute; they carry no dates, status or paths into the record. A change users can
see is written for both: in full in the record, in `docs/` as a user needs it.
<!-- house:end -->

<!-- house:block Before editing -->
1. See where the tree is: `git --no-optional-locks status --short --branch` and
   `git --no-optional-locks log --oneline -10`. The maintainer's uncommitted work is in the tree: preserve
   it, and do not report it as yours.
2. Read the narrowest skill for the task, and the policy it names. For Fortran, read
   `scripts/house/fortran_policy.md` and the repository's modern-fortran skill.
3. Find the owner of what you change in the generated code map, then with `rg`. Do not guess ownership from
   file names.
<!-- house:end -->

<!-- house:block Working rules -->
- Prefer the repository's existing patterns over new abstractions. Keep a change inside the part of the code
  that owns it: a narrow fix is not a refactoring.
- Preserve changes in the working tree that are not part of the task.
- Before writing a helper, look for its owner and extend it. A second copy of a routine is a defect.
- A second code path for the same computation needs a measured gain above 30 %.
- Whether new behaviour sits behind an opt-in key, and what its default is, is decided case by case with the
  maintainer. Where there is a key, validate it and test both of its paths.
- Delete dead code when you find it, with the tests that exist only for it. That code is dead is proved by the
  compiler, not by a search.
- A generated file is never edited: change its generator or its input.
- Python that the build or the gate runs uses the standard library and nothing newer than 3.7.
- A rule that reading can check gets its check in the same change, with a planted violation shown to fail. The
  findings it still allows are counted in a ledger, and a count may only fall. A rule that holds for SIMPLE,
  XEMA and mlx-fortran alike goes into SIMPLE's `scripts/house/` and is copied from there.
- Never claim a result you do not have. Say what was built and run, with the results, and what is unverified.
<!-- house:end -->

<!-- house:block Fortran conventions -->
`scripts/house/fortran_policy.md` is the rule set of the three repositories. The rules broken most easily:

- Every import is `use ..., only:`, and `implicit none` stands in every module. A library module lists its
  exports in one `public ::` block followed by a bare `private`; a module of constants exports all it holds.
- One module or submodule per file, named like the file, opened by one `!@descr:` line.
- Comments open with `!`, without Doxygen markup (`!>`, `!<`, `\brief`). They are short, say why, and cite no
  document, plan, decision or date.
- No `block`, no `goto`, no operator interface blocks. Constants are written in CAPITALS.
- Stateful types have `new` and an idempotent `kill`. Required arguments come before optional ones.
- Fortran does not short-circuit: a guard and the access it protects never share one expression.
- Run the repository's formatters on every Fortran file you touched, and on no other.
<!-- house:end -->

<!-- house:block Building and testing -->
- Building and testing are part of the work, not left for the maintainer. Long runs go in the background.
- `scripts/check_tree.sh` is the static gate: every check that needs no compiler, in seconds. Every build
  script runs it first and stops on a broken rule, and `.github/workflows/static_gate.yml` runs it on every
  push. Run it before you hand work over.
- A test can fail, and its failure reaches the exit status. Expected values come from outside the code under
  test, seeds are fixed, and tests leave no files behind. The number of test processes is budgeted: add checks
  to an existing suite before adding a process. `test_environment_policy.md` is the rule set.
- A check that comes with a fix is shown to fail without it.
- A warning is fixed in the code, never silenced. `compile_time_policy.md` is the rule set for targets, flags
  and imports.
<!-- house:end -->

<!-- house:block Version control -->
- Git is read-only by default: `status`, `log`, `diff`, `show`, `blame`, `grep` and `ls-files`, with
  `--no-optional-locks`. Never `stash`, `checkout`, `switch`, `restore`, `reset`, `clean`, `merge`, `rebase`,
  `cherry-pick` or `revert`, not even for a moment: a `stash` has undone uncommitted work before.
- Leave every change unstaged in the working tree, where the maintainer reviews it, and say which changes are
  ready. A rename or deletion the change needs is done with plain `mv` or `rm`, or described for the maintainer.
- Commit only when the maintainer asks for that commit. Add the paths it covers by name, never with a wildcard
  or `-A`, and never the maintainer's own `.claude/settings.json` unless asked. Write no attribution line.
- Never push. An unattended run never commits.
<!-- house:end -->

<!-- house:block Maintaining these instructions -->
After a significant task, propose a small update where a pattern or a trap is worth keeping: a contract in its
policy, a way of working here, a summary in the skill, the reason in the register, with a check where reading can
check it. Edit a skill only when the maintainer asks for it or approves it. Keep the texts short and true to what
the repository does; dates, measurements and rejected alternatives belong in the records, not here.
<!-- house:end -->
