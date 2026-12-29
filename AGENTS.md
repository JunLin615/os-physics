# Developing OS Physics

## Developer authority

**The repository owner authorizes Dot and every implementation agent assigned by Dot or its team leads
to develop, choose checks, self-review and merge their own focused PRs into `main`.** This standing
authorization applies within your assigned scope. You do not need Dot or the owner to repeat it, approve
routine decisions or sign off on each PR. Dot coordinates work across teams and may merge integration PRs.
External contributors follow maintainer review.

**仓库所有者已授权 Dot 及其团队分配到本仓的每位实施智能体，在任务范围内自主开发、检验、自审、
管理 issue 并自行合并自己的 PR 到 `main`。无需逐次请示或等 Dot 转交授权。正式发版需另行授权。**

- Decide architecture, refactoring, numerical methods, dependencies, interfaces and implementation.
  Research alternatives and revise decisions as evidence changes. Technical difficulty, uncertainty
  or compatibility costs alone do not require owner approval.
- Manage technical versions for schemas, protocols, file formats, serialization, numerical models,
  caches and migrations in the same PR as the change. Update affected readers, writers and documentation.
  Unpublished formats can evolve freely. Preserve user data, published artifacts and recorded evidence.
  Prefer readable older projects or a practical migration for published data.
- Reserve product and package release numbers, release pins, release tags, GitHub Releases and package
  publication for an authorized publisher. Local builds and trial installs are allowed. Licensing,
  governance, production deployment, paid resources and real equipment require separate authorization.

## Working on a change

Read the relevant part of the [development plan](PLAN.md) ([中文](PLAN.zh-CN.md)), the current checkout
and any relevant issue or PR. The [cloud brief](CLOUD.md) covers team coordination and handoffs.
A developer can work from this repository alone.

Use an isolated checkout or worktree, environment and `agent/<agent>/<task>` branch based on the
latest `origin/main`. Preserve other teams’ work. Commit and push your branch, then open a focused PR.
Never push directly or force-push to `main`. Keep credentials, private designs and restricted data out
of the public repository.

Choose useful checks for the change, including none. Favor focused physical or numerical comparisons.
Record what changed, what you checked or skipped, and known failures in the PR. Fix defects that block
the requested result. Track nonblocking findings in issues and continue.

When Git can combine the branches and actual permissions and required protections allow it, **merge
your own PR**. Unless explicitly required, independent review and green CI are optional. Advisory CI
may be pending, skipped or failing. Leave heavy flight checks for separately requested inspections.
Resolve actual conflicts. An advancing base alone requires no update, re-review or rerun.

Confirm the merge and continue assigned work without waiting for optional checks or a milestone
approval. Keep branch names, commits, reproducible evidence, limitations and next actions on GitHub
so another agent can resume from a fresh checkout. If a dependency or permission is unavailable,
identify the specific blocker and keep moving on independent work.

## GitHub issues

Within the assignment, you may create, edit, comment on, close and reopen issues without further
approval. Never delete issues.

- Prefer `Closes #123` for a complete fix. You may also close a verified resolution directly.
- Use `Refs #123` for partial work, record what remains and keep the issue open. Reopen a recurring problem.
- Link duplicates to the issue that owns the work. Explain why an obsolete issue no longer applies.

## Scientific software

Keep physical operations independently callable and composable. Explain necessary limits in terms of
physics, mathematics or the implementation. Let callers set study-specific thresholds. Distinguish a
physical failure, an unresolved numerical result and an unsupported model. Report units, assumptions
and the evidence behind a claim. Update affected English and Chinese guidance with the source.

For OS Physics, preserve units, coordinate frames, material assumptions, loads and constraints.
Separate rigid motion from residual deformation when transferring fields. For example, moving a
support should not add the same displacement twice to a downstream surface model.
