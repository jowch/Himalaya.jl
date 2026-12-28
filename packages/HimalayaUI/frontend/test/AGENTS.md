# frontend/test — Vitest + React Testing Library

Unit tests for `frontend/src/`. JSDOM environment.

## Capture once when slicing a slow run

```bash
npm test > /tmp/vitest.out 2>&1
grep -E "FAIL|passed|failed" /tmp/vitest.out
```

Single-file run:

```bash
node_modules/.bin/vitest run test/workspace/WorkspacePage.test.tsx
```

## RTL over `document.querySelector`

For DOM assertions use `screen.getByText("X").closest("li")` + `toHaveAttribute` rather than `document.querySelector` — the latter bypasses RTL's async-aware retry logic and produces flaky tests under React 18 concurrent rendering.

## `data-testid` / `data-*` over class strings

Never read a CSS class in a test. Classes change when styling evolves, and JSDOM applies no CSS, so a class assertion proves nothing about the look. `npm run lint` enforces this over `test/` and `e2e/` with `tests/no-class-reads` (`scripts/eslint-class-reads.mjs`): it bans `.className`, `.classList`, `toHaveClass`, `getAttribute("class")` and class selectors such as `querySelector("span.truncate")`.

- **State or meaning:** assert a role, an `aria-*` attribute, or a `data-*` attribute the component exposes on purpose (`data-active`, `data-tone`, `data-pressed`).
- **Look that matters** (a product decision, or a size, cursor or colour that carries meaning): check the computed style in Playwright, where the CSS is real. See `e2e/look.spec.ts`.
- **Look that doesn't matter:** don't test it.

`test/ui/placement.test.tsx` is the one file exempt. It checks that a primitive puts its consumer's `className` on its outer element, using a made-up class; add a row there for a new primitive that takes one.

## JSDOM `fetch` interceptor pattern

`new Request(input, init)` **throws under JSDOM** (no constructor in the test environment). When spying on global `fetch` to assert headers/URLs:

```ts
const url = typeof input === "string" ? input : String(input);
const headers = init?.headers;
```

Don't construct a `Request` to introspect the call. See `test/queue/authHeaders.test.ts` for the canonical pattern.

## ResizeObserver stub

JSDOM doesn't ship `ResizeObserver`. `test/setup.ts` provides a no-op stub so components that measure themselves (`LabelRow`, `PlotFrame`) can render. Don't strip the stub even if a passing test seems not to need it — the production component code path still references the global.

## Mutation report (trial)

On every PR, CI makes small breakages to the changed `src/` lines (flips a condition, drops a call) and reports the ones no Vitest test notices. The job never blocks a merge, because it isn't part of "CI ok". It is green whatever it finds, and red only when it couldn't make a report.

Read it on the PR's checks page under "Mutation report (never blocks)", or from the command line:

```bash
id=$(gh api "repos/{owner}/{repo}/commits/SHA/check-runs?per_page=100" --jq '.check_runs[] | select(.name | startswith("Mutation report")) | .id')
gh api "repos/{owner}/{repo}/check-runs/$id/annotations" --jq '.[] | select(.title == "Mutation report") | .message'
```

Run it locally with `npm run mutation:report`. The first run adds Stryker to `node_modules`, and leaves `package.json` and the lockfile alone. It reads tracked files, so `git add` new ones first.

- **It is a list of leads, not findings.** Check each line before raising it. Some changes make no difference to behaviour (`<` against `<=` on a tie), and Playwright may cover a line that Vitest doesn't.
- **A clean report doesn't mean the tests are good.** It can't see a missing prop, the wrong variable passed or anything in Julia, and it only breaks an expression whose every line changed. It skips strings, `?.`, array literals and code that runs once at import, because those were mostly noise or slow, and says how many it skipped. Keep doing your own checks.
- **Reviewers: end the review with one line** so the trial can be judged: `Mutation report: N rows listed, M worth a test`. A row is one `-` line of the report. A long annotation ends with how many more rows are in the job log (`gh api repos/{owner}/{repo}/actions/jobs/$id/logs`); count those too.

## Anti-patterns

- Don't import production singletons (`useAppState`, query client) without resetting them — leakage between tests causes order-dependent failures.
- Don't synthesize SSE events by hand-rolling JSON — use the `applyRemoteToCache` test helpers in `src/lib/queue/testHelpers.ts`.
