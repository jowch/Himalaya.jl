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

## Anti-patterns

- Don't import production singletons (`useAppState`, query client) without resetting them — leakage between tests causes order-dependent failures.
- Don't synthesize SSE events by hand-rolling JSON — use the `applyRemoteToCache` test helpers in `src/lib/queue/testHelpers.ts`.
