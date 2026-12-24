# Changelog fragments

Every PR that changes behaviour adds one fragment here instead of editing
`CHANGELOG.md`, so concurrent PRs never conflict on the changelog.

- Name: `<PR-or-issue>.<type>.md`, e.g. `336.changed.md`. With no number, use
  `+<slug>.<type>.md`.
- Types: `added`, `changed`, `removed`, `fixed`, `performance`, `security`.
- Content: markdown with no leading `- ` (the bullet is added at release).
  Open with a bold lead and cite the issue or PR inline, e.g.
  `**Bold lead** (#336). Detail…`.
- Preview: `pixi run changelog-draft`.

At release, `pixi run changelog X.Y.Z` compiles the fragments into
`CHANGELOG.md` and removes them.

CI requires a fragment on every pull request. Changes that need none (CI, build
plumbing, docs only) take the `skip-changelog` label.
