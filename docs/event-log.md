# Event log, hash memoization, and SSE multiplayer

This is the load-bearing reference for the Plan 7 architecture in
`packages/HimalayaUI`. Three coupled concerns:

1. **Event log + dispatcher** — `user_actions` is the source of truth for
   curation; view tables (`peak_curations`, `index_group_members`) are
   materialized exclusively by one dispatcher function.
2. **Hash memoization** — `findpeaks` and `indexpeaks` skip when their
   inputs are bit-identical to the last successful run.
3. **SSE multiplayer** — every successful event broadcasts to every
   connected client; clients invalidate scoped TanStack Query keys for
   the affected exposure.

Read this before touching `events.jl`, `hash.jl`, the `apply_event!` call
sites in `routes_*.jl`, or the SSE handler in `server.jl`.

---

## 1. The dispatcher contract

> **`update_view_for_event!` is the sole writer to view tables.**

Concretely: no route, migration, or pipeline function may `INSERT` /
`DELETE` into `peak_curations` or `index_group_members` except by going
through `apply_event!`. The dispatcher is the only function with
SQL-against-view-tables in `events.jl`, and the rest of the codebase is
expected to honour that.

Why it matters: `rebuild_views_from_log!` re-folds every event for an
exposure from `user_actions` and asserts the resulting view state matches
what live writes produced. If a route writes directly to
`peak_curations`, the rebuild reproduces the wrong state and the property
test catches it — but only for the event kinds the test exercises. New
view-writing event kinds need a corresponding dispatcher branch *and* a
round-trip test in `test_events.jl`.

### Event kinds today

**View-producing — route through `apply_event!`, dispatcher writes a view row:**

| Kind | Dispatcher action |
|---|---|
| `peak_added` | `INSERT INTO peak_curations(kind='add', q=…)` |
| `peak_excluded` | `INSERT INTO peak_curations(kind='exclude', q=…)` |
| `peak_unexcluded` | delete the `exclude` rows listed in `payload.curation_qs` (see Un-exclude and replay) (the route stamps `undoes_event_id` onto the `user_actions` row when resolvable — see Atomicity note) |
| `assignment_add` | UPSERT `assignments` → `indexed`; `INSERT OR IGNORE INTO assignment_members(exposure_id, index_id)` (entity_type=`exposure`, payload `{index_id}`) |
| `assignment_remove` | `DELETE FROM assignment_members WHERE exposure_id=… AND index_id=…` (entity_type=`exposure`, payload `{index_id}`) |
| `sample_call_set_state` | UPSERT `sample_calls.state`; clears `assignment_members` on every frame of the sample when state ≠ `indexed` (entity_type=`sample`, payload `{state}`) |
| `assignment_set_state` | Legacy, no longer emitted. Replays as before and also upserts the frame's sample into `sample_calls` (entity_type=`exposure`, payload `{state}`) |
| `label_added` | UPSERT `sample_labels` → `state='confirmed'`, unique per sample ignoring case; confirms a suggestion and brings back a removed label (entity_type=`sample`, payload `{label, experiment_id}`) |
| `label_removed` | UPSERT `sample_labels` → `state='removed'`; the row stays so a rescan never suggests the label again (entity_type=`sample`, payload `{label, experiment_id}`) |
| `label_suggestion_restored` | UPSERT `sample_labels` → `state='suggested', source='ingest'`; undo of confirming or dismissing a suggestion. The route skips it when the sample has no such label or it is already suggested. It cannot tell a former suggestion from a label a user typed (`label_added` sets `source='user'`), so the caller must only send it for a row it saw as suggested; the workspace's undo is the only caller (entity_type=`sample`, payload `{label, experiment_id}`) |
| `tag_color_set` | UPSERT `label_colors` (unique per label ignoring case) to the colour, or DELETE the row when `color` is null so the label falls back to its default (blue for a built-in, violet otherwise). One colour per label name for the whole app (entity_type=`tag`, entity_id=0 `LABEL_COLOR_ENTITY_ID`, payload `{label, color}`). The kind and entity_type keep the old "tag" name because log rows are history; the table was `tag_colors` before `migrate_label_colors!` renamed it. |
| `compares_changed` | Applies one change to a sample's saved comparisons: DELETE the `remove` refs from `sample_compares`, `INSERT OR IGNORE` the `add` refs with `added_by` from the event's user, then, only when the payload has the `subtraction` key, UPSERT `sample_subtractions` with a sample id, UPSERT it with a null `ref_sample_id` for the string `"none"` (an autosampler sample's subtraction turned off), or DELETE it for null (back to the default, or cleared). The route sends only real changes, and when it removes the subtracted ref without naming a new one it adds `subtraction: null` (entity_type=`sample`, payload `{add?, remove?, subtraction?, experiment_id}`). |

**Curation matching.** Curations keep the `q` the user recorded; replay never rewrites them. They attach to auto peaks at read time, in `peak_matching.jl`. Each curation looks at its nearest auto peak within `peak_match_tol(q, q_step)` and attaches only to that one (ties go to the lower `auto_peaks.id`). An `exclude` hides that peak; if several excludes share a nearest peak, the closest one owns it and the rest do nothing. An `add` replaces its nearest auto peak, so a user peak never sits beside an auto peak as a doublet, unless that nearest peak is excluded, in which case the add replaces nothing (the usual correction is "exclude the misplaced peak, add one at the right spot"). The tolerance is `max(1e-6, 0.001·|q|, 6·q_step)`. `q_step` is `exposures.q_step`, the median spacing of the trace's q grid, written by `analyze_exposure!` whenever it reads the trace. With `q_step` NULL the tolerance is the original `max(1e-6, 0.001·|q|)`, an exclude hides every auto peak within it, and an `add` replaces nothing. The effective peaks, the inputs hash, the peaks API and the speculative peak rows all read the same masks (`curation_flags`).

**Un-exclude and replay.** The route records the q values of the exclude rows it deletes in the `peak_unexcluded` payload (`curation_qs`): every exclude whose nearest auto peak is the target. The dispatcher deletes exactly those rows (one per recorded q), so replay does not depend on `q_step` or on the current `auto_peaks`. Events without `curation_qs` (old logs, direct callers) fall back to the same rule evaluated against the current `auto_peaks` and `q_step`. The route skips the event when the peak is not excluded.

**When `q_step` is first filled.** Exposures analysed before `q_step` existed get it on their next trace read, which can trigger a one-time re-index. Existing curations can change meaning at that point: an old `add` within 6 grid points of an auto peak now replaces that peak, and an exclude recorded for a peak that has since moved now attaches to it. The frontend does not re-derive matching: every confirmed peak mutation, own or remote, refetches the exposure's peak list once no peak mutation for that exposure is pending (`lib/queue/refreshPeaks.ts`). A peak replaced by an `add` is omitted from the listing.

`assignment_add` also upserts the frame's sample into `sample_calls` as `indexed`.

`label_added` also sets `source='user'`, so a confirmed suggestion reads the same
live and after a rebuild. Suggested labels are the one `sample_labels` write
outside the log. `suggest_labels!` (`label_suggestions.jl`) inserts
`state='suggested', source='ingest'` rows directly at the end of each ingest
pass and once on open (the `label_suggestions_v1` migration). They have no
`user_actions` row, so `rebuild_views_from_log!` drops them, and
`suggest_labels_for_experiment!` puts them back. A suggestion never overwrites a
row, so a user's confirm or remove always wins.

**Route through `apply_event!` for entity-type discipline, but no view write:**
`peak_removed`, `speculative_created`, `speculative_deleted`, and
`experiment_updated` (entity_type=`experiment`, payload: the patched fields,
e.g. `{name}` or `{description: null}`; `PATCH /api/experiments/{id}` writes the
row itself and the frontend merges the payload into the experiment caches),
and `setup_updated` (entity_type=`setup`, payload: `experiment_id` plus the
patched `name`/`display_name` or `included`; `PATCH /api/setups/{id}` writes
the row and the frontend merges it into that experiment's `setups`).
Using
`apply_event!` (with `entity_type='exposure'`) keeps these visible to
`idx_events_by_exposure` so per-exposure folds find them; the dispatcher
returns `nothing` for these kinds.

**Retired no-op guards:** `index_confirmed` and `index_unconfirmed` are
legacy group-membership kinds (plotting redesign D-10). The dispatcher
keeps explicit no-op guards for them
(`(kind == "index_confirmed" || kind == "index_unconfirmed") && return nothing`)
so old event logs still fold cleanly, but they write nothing. The
`/groups` routes that emitted them are gone and the `index_group_members`
write was removed; confirmation is now carried by `assignment_add` /
`assignment_remove` writing `assignment_members`. The series, comparison,
sample chat and legacy tag kinds (`add_tag`, `remove_tag`, `edit_tag`;
`RETIRED_EVENT_KINDS` in `events.jl`, deleted 2026-11-21) get one shared
guard for the same reason. Their `user_actions` rows stay in the log, and
`open_db` drops their tables (`RETIRED_TABLES` in `db.jl`).

**Pure log events — use `log_action!`** (no view side effect, no
broadcast routing through the dispatcher):
`set_exposure_status`, `update_sample`, `analyze`,
`scan`, `experiment_created`, `setups_added`. The dispatcher carries explicit no-op
`return nothing` guards for the view-less kinds (`set_exposure_status`,
`update_sample`, `set_selection`, …). Old `select_exposure` rows are a retired kind.
`set_selection` replaces which images a sample analyzes; see
[image-selection.md](image-selection.md).

`set_exposure_status` is audit-only: it records a Drop action but
produces no view. There is a single screening verb — **Drop** (the X key) —
and it is a toggle: it flips status between `rejected` (dropped) and `null`
(the default un-culled state, simply not-rejected). There is no distinct
positive "kept" state and no separate Keep verb. The legacy `accepted` value
is write-dead (the UI never emits it again) — the DB CHECK still permits it,
so old logs fold cleanly and no migration is needed.

`analyze_run` is *not* a `log_action!` event: it is emitted via
`apply_event!(InTransaction(), …)` in `pipeline.jl` and broadcast through
`_maybe_broadcast_event!`, with a dispatcher no-op `return nothing` guard
and the §3a no-op suppression rule (suppress both frame and durable row
when both skip flags are true).

### Review pins and snapshots are not views

`apply_event!(InTransaction(), …)` calls `record_event_reviews!` after the
dispatcher, on a fresh insert only. For the kinds in `REVIEW_EXPOSURE_KINDS`
(peak add, remove, exclude, un-exclude; assignment add, remove, state;
`set_exposure_status`; the retired index confirm kinds are never emitted and
are not in the list) it pins the event's
exposure, and for `sample_call_set_state` every exposure of the sample.
Pinning
sets `exposures.reviewed_at` if it is NULL and appends a `peak_reviews` row with
the exposure's `auto_peaks` (q, `found_by`, `model_id`) at that moment. It runs
in the event's transaction, so a failing event writes neither, and an
idempotent retry writes nothing. It runs for payload-less events too.

The snapshot's `direct` flag is 1 for the peak and assignment kinds on the
exposure itself and 0 for sample calls and `set_exposure_status`. Callers can
override it with `review_direct`; `_clear_frame_call!` (a `keep_call` bridge)
passes `false`. Only direct snapshots make an exposure a training label. The
share-bridged-labels and share-bridged-calls migrations run inside
`without_review_pins`, so their events pin nothing.

`reviewed_at` and `peak_reviews` are **bookkeeping, not views**.
`rebuild_views_from_log!` calls `update_view_for_event!` directly, never
`apply_event!`, so it does not touch them. They cannot be rebuilt from the log:
a snapshot holds auto peaks as they were at event time, and a re-detection
changes them. A rebuild therefore preserves them, which is also what labels
need. The `peak_provenance_v1` migration backfills them for events that
predate the tables (`backfilled = 1`, `event_id` NULL). Events written by
migrations through `_log_migration_event!` bypass `apply_event!` and pin
nothing. Deleting an experiment deletes its snapshots.

### Phase calls belong to the sample (#350)

A sample's phase call is one sample-level record. Its state (`indexed`,
`form_factor`, `null`) lives in `sample_calls`. Its members are the union of
`assignment_members` across all of the sample's frames, kept or dropped. Each
member stays keyed by the frame its index lives on, so the per-frame
`assignment_add` / `assignment_remove` contract is unchanged. Dropping a frame
never clears the call. `GET /api/samples` reports `phase` (the top-scored
member) and `call_phases` (every phase in the call) from the sample, not from
the analyzed image. `GET /api/samples/{id}/call` returns the whole call,
and `POST /api/samples/{id}/call/state` sets the state.

`migrate_sample_calls!` (`sample_calls_v1`, run by `open_db`) moves existing
calls. Per sample it considers only frames that still carry a call (members,
or a non-indexed state). Among those it keeps the frame the user edited last
(the newest `assignment_*` event), else the frame the old UI opened on, else the
lowest id. Members on the other frames are removed: the old UI never showed
them together, so the union would surface stale picks. The kept frame's state
becomes the sample's state. The migration writes these changes as logged
events (`assignment_remove` per dropped member, then one
`sample_call_set_state`, with no user), folded through the dispatcher, so the
log still reproduces the view.

`rebuild_views_from_log!` folds across entities for calls. For an exposure it
folds that exposure's events, its sample's `sample_call_set_state` events
(clearing only this exposure's members) and the sample state set by sibling
frames' `assignment_add` / `assignment_set_state`, all in id order. For a
sample it folds the sample's events and every call event on its frames.
`exposure_moved` marks the destination sample `indexed` when the moved frame
carries members. Deleting an experiment deletes its `sample_calls` rows.

### Payload contract

The dispatcher sees `payload` as a `JSON.Object` (or `nothing`),
re-parsed by `payload_as_replayed` from `payload_json` *inside* `apply_event!` so the live path
and `rebuild_views_from_log!` see exactly the same shape. Branch code
accesses fields uniformly via `payload.q` style — `JSON.Object` supports
both symbol and string keys so the symbol-vs-string footgun is
neutralised at the boundary.

### Atomicity

`apply_event!` opens a single `SQLite.transaction` covering both the
`user_actions` insert and the dispatcher's view writes. Either both
commit or neither does. Routes that wrap multiple events (e.g.
speculative create + delete, or a curation followed by an `analyze_run`)
run inside `with_idempotency(db, req) do … end`'s outer transaction and
use the `apply_event!(InTransaction(), …)` variant, which participates in
that outer tx and defers its SSE frame to the post-commit broadcast
queue. See §3a for the full picture; `routes_peaks.jl` and
`routes_analysis.jl` follow this pattern.

The route also stamps `undoes_event_id` onto the `user_actions` row when
an event undoes a prior one (e.g. `routes_peaks.jl` passes
`undoes_event_id = undoes` for `peak_unexcluded`) — this is a call-site
argument to `apply_event!`, not something the dispatcher's view DELETE
writes.

### Return shape

```julia
(event_id, view_row_id) = apply_event!(db, req; kind, entity_type, …)
```

`view_row_id` is the lastrowid of any INSERT the dispatcher performed,
or `nothing` for DELETE / no-op branches. Routes that need the inserted
row id (e.g. `POST /api/peaks` returning the new curation id) use this
field directly instead of re-querying by `q` — the re-query path was
prone to a concurrent-add collision where two same-q POSTs both saw the
larger id.

---

## 2. Hash memoization

Three SHA-256 hashes drive skip-when-unchanged:

| Column | Source | Skips when matched |
|---|---|---|
| `exposures.trace_hash` | `hash_trace_file(.dat path)` — bytes of the integration file | `findpeaks` |
| `exposures.analysis_inputs_hash` | `hash_peak_set(eff)` — sorted `(q, sharpness)` Float64 tuples | `indexpeaks` |
| `indices.inputs_hash` | snapshot of the `analysis_inputs_hash` that produced this index | drives the stale-indices alert |

**Skip predicate (both stages):**

```
skip = stored_hash == new_hash AND row_count > 0
```

The `row_count > 0` clause is load-bearing. A bare `stored_hash == new_hash`
check would short-circuit on a fresh DB whose hashes happened to match
defaults (or on a DB where the rows had been deleted out-of-band) without
actually having anything to read back. The `analyze_run` event payload
records the full skip predicate's outcome — instrumentation must reflect
the real branch taken, not the hash comparison alone.

**Staleness is derived.** An index is stale when its `inputs_hash` differs from its exposure's current `analysis_inputs_hash`; there is no `status='stale'` enum and no write-side "mark stale" call. No UI shows staleness today.

**`hash_peak_set` is order-independent.** Inputs are sorted by `q` before
hashing, so an exclude-then-add or add-then-exclude that lands on the
same final peak set produces the same hash. This is the contract that
makes "no-op rerun → skip indexpeaks" hold across curation orderings.
There is a regression test for this in `test_pipeline.jl`.

**Why `peak_curations` has no `sharpness` column.** Sharpness is
deliberately *not* persisted on curations: storing it would decouple it
from the trace, so `analysis_inputs_hash` would lie when the trace bytes
change but the curation `q` stays put. Instead `effective_peaks` re-derives
sharpness for every `kind='add'` curation from `Himalaya.sharpness(I)` on
each analyze call, so the `(q, sharpness)` tuples fed to `hash_peak_set`
always reflect the current trace. Adding a `sharpness` column to
`peak_curations` would silently break this memoization invariant.

**Hash migration.** Pre-Plan-7 DBs have NULL hashes; the first
`analyze_exposure!` on each exposure populates them. No backfill is
needed.

---

## 2a. The analyze wipe / re-attach invariants

Every `analyze_exposure!` **wipes and re-inserts** all `auto` indices and
peaks with fresh PKs, then re-attaches the prior curation onto the new
candidates. Three load-bearing invariants live only in `pipeline.jl`
comments today:

- **`MEMBER_REATTACH_RELTOL = 0.05`** (`pipeline.jl:83`). A pre-wipe
  assignment member matches a post-rebuild candidate of the same phase
  only within a 5% basis change (`|Δbasis| ≤ 0.05·basis`). Beyond that it
  is silently dropped and reported in the SSE `assignment_dropped` field.
- **One-candidate-per-identity.** Two snapshot members of the same phase
  whose bases both fall within tolerance of *one* new candidate must NOT
  merge: the new candidate is claimed by exactly one identity
  (`claimed_new_ids`), and the later claimant (snapshot order is phase,
  basis) is dropped+reported, not reassigned to the next-nearest
  candidate. Re-attach is an identity match, not an assignment problem.
- **Fresh analysis never seeds `assignment_members`.** A never-curated
  exposure (`had_assignment_members` false) comes out with an empty
  assignment and reads as unindexed; the auto group still computes (it
  feeds scoring/ordering and the legacy `index_groups` export) but it no
  longer seeds the durable cart. Only reanalysis of an already-curated
  exposure re-attaches members. (`pipeline.jl:568-626`.)

### Speculative indices survive the wipe; their `index_peaks` FKs are re-resolved

User-drawn `speculative` indices persist as rows across the auto-peak
wipe, but their `index_peaks` peak FKs would dangle (auto peaks are
re-detected with new ids). They are re-resolved from a q-value snapshot
taken **before** the wipe, with three fallbacks for the working basis: (1)
≥2 snapshot peaks still match live peaks → refit basis from them; (2) <2
survive → stale-recovery from the stored snapshot q-values (the user's
hypothesis); (3) last resort → the persisted `indices.basis`. An
auto-discovery pass then pulls in NEW peaks within `SNAP_TOL` (0.0025
relative, `speculative.jl:11`) for unfilled ratio positions; an index that
still can't fill ≥2 positions is marked `status='stale'`. Any new code
path that mutates `auto_peaks` without going through this snapshot +
re-resolve will silently corrupt speculative peak references on every
future reanalysis. (`pipeline.jl:299-551`.)

---

## 3. SSE multiplayer

### Server side (`server.jl`)

```
GET /api/events
  Content-Type: text/event-stream
  Cache-Control: no-cache
  X-Accel-Buffering: no       ← required for nginx
```

Architecture: a handler registered with `@stream` (`routing.jl`) receives an
`HTTP.Stream` directly. Each subscriber gets a per-task `Channel{String}` for pending
frames plus a per-subscriber `Timer` that pushes an `event: heartbeat` frame every
15 s. The handler loop is just `for frame in pending` — race-free, no
busy-poll.

Both headers matter for deployment:

- `Cache-Control: no-cache` keeps proxies from caching the stream.
- `X-Accel-Buffering: no` defeats nginx's response buffering. Without
  this, nginx batches frames until the buffer fills and the multiplayer
  experience feels broken even though the backend is fine.

### Broadcast semantics

`broadcast_event!` fires from `apply_event!` *after* the transaction
commits. Implications:

- Subscribers never see an event that was rolled back.
- Process death between commit and broadcast loses the frame, but the
  event is durable in `user_actions`. Clients reconcile on reconnect by
  refetching: `App` opens the stream through `lib/liveStream.ts`, and
  every `open` after the first runs `lib/queue/reconnectRefresh.ts`. That
  invalidates every query except raw exposure traces, and it waits until no
  mutation is pending, so a refetch can't overwrite an optimistic edit that
  is still retrying.
- The backend writes `retry: 3000` as soon as a stream opens (so `open`
  fires immediately) and an `event: heartbeat` every 15 s. A dev or preview
  proxy can keep the stream open after the backend dies. `liveStream`
  replaces a stream that has been silent for 40 s. When the browser gives up
  on a non-200 answer (the proxy's 500 while the backend is down),
  `liveStream` opens a new stream with 1–5 s backoff. `vite.config.ts` also
  ends the proxied response when the upstream closes.
- `e2e/reconnect.spec.ts` covers a clean end of stream and a 500.
- A re-index run from the CLI (`analyze`) in another process broadcasts
  only to subscribers of that process, so it never reaches pages open on the
  running server. They keep the data they have cached until a reload, which
  is why `verify_truth.sh` reads step 7 with `check-truth --ui --reload`.
- Slow subscribers (channel full) and disconnected subscribers (channel
  closed) are pruned via `_try_put!` rather than blocking the broadcast
  loop. A pruned subscriber reconnects on the EventSource side and gets
  a fresh subscription.

### Client side (`src/lib/queue/replayCoordinator.ts` + `applyRemoteToCache.ts`)

`handleRemoteEvent(remote, qc, mc)` (in `replayCoordinator.ts`) drives SSE
intake; cache folding lives in `applyRemoteToCache(remote, qc)`
(`applyRemoteToCache.ts`). Together they:

1. Parse the JSON frame; ignore on parse error or missing `entity_id`.
2. **Self-echo filter.** Skip if `remote.client_id === getClientId()`
   (the per-tab id from `lib/clientId.ts`). The
   `clientId` is a per-tab UUID minted into `sessionStorage` on first
   load (see `lib/clientId.ts`); it survives reload but is scoped to a
   single browser tab. Each mutation sends it via the `X-Client-Id`
   header, the backend stamps it onto the `user_actions` row, and the
   SSE frame echoes it back — so the originating tab drops its own
   echo while every *other* subscriber (including other tabs of the
   same user) processes it normally. The `actor` field is still on
   every frame for future presence/attribution UI, but it no longer
   gates routing.
3. System-emitted events have no `client_id` (e.g. `analyze_run`
   issued by `_system_request()` during an ingest scan or the CLI `analyze`). These broadcast to
   *all* tabs — there's no originating tab to suppress.
4. Dispatch on `remote.kind` via `applyRemoteToCache`'s switch
   statement — each event kind has a per-kind cache merge branch
   (e.g. `peak_added` writes the new peak row, `sample_bridged`
   refetches the experiment's bridges). No `entity_type` filter; all event
   kinds are forwarded. Unknown kinds fall through to a default
   invalidate-by-entity-id fallback.

The EventSource connection is bound to `src/App.tsx` (`App`)'s
mount/unmount only; `clientId` is stable for the lifetime of the tab, so
no listener recycling is needed.

### Conflict resolution

Multiplayer is last-write-wins, with no `If-Match`/409 path and no conflict UI
(decided 2026-06-03). Undo in the workspace reads the server before it restores
anything, so it never overwrites another user's newer edit. Versioning is still
open; see `docs/future-feature-ideas.md` §"Multi-user / review".

---

## 3a. Mutation queue + idempotency (Plan 8)

The frontend mutation queue and the backend `with_idempotency` wrapper compose
with the dispatcher and SSE contracts above. The queue does not replace
`apply_event!`; it layers request-level deduplication and replay-as-rerun on
top of it.

**Full architecture:** [docs/mutation-queue.md](mutation-queue.md). It
covers `client_op_id` lifecycle, the deferred-promise pattern, the
replay-as-rerun algorithm, the `InTransaction` sentinel, the post-commit
broadcast queue, and the optimistic-id-negativity invariant.

The pieces that interact directly with the dispatcher / SSE contracts in
this doc:

- **`apply_event!` has two methods.** The public `apply_event!(db, req; …)`
  opens its own savepoint and broadcasts immediately. The
  `apply_event!(InTransaction(), db, req; …)` variant participates in the
  caller's outer transaction (used by `with_idempotency`) and never
  broadcasts on its own — its frame is queued for post-commit flush.
- **`broadcast_event!` SSE frames carry `client_op_id` and `ts`** in
  addition to the fields described in §3 above. Curation routes that
  recompute analysis also attach an optional `post_state` envelope
  (`{ analysis_inputs_hash, indices, assignment: { state, members } }`,
  plus `assignment_dropped: [phases…]` only when the reanalysis dropped
  assignment members whose phase+basis identity failed to re-attach —
  F-WIPE W1) so subscribers can replay-without-refetch. `assignment_dropped`
  is a PER-MEMBER list — phases may repeat when multiple distinct members of
  one phase drop (including two members merging onto a single re-attached
  candidate); consumers aggregate. The `assignment` envelope is serialized
  by the same `_assignment_post_state` helper the `assignment_*` frames use.
  `analyze_run` frames carry the SAME envelope (the wipe/re-attach runs on
  manual reanalyze too): the manual exposure-analyze route builds it via
  `_enrich_curation_post_state`, and the non-deferred CLI / experiment-wide
  path builds it inside `analyze_exposure!` — both with `assignment_dropped`
  only when non-empty.
- **`analyze_run` events suppress both the frame and the durable row**
  when both `findpeaks_skipped` and `indexpeaks_skipped` are true. Hashes
  already prove no-op-ness; a count of "nothing happened" offers no
  load-bearing observability value. (The trace-unchanged fast path skips
  the row entirely; the manual analyze route's slow-path no-op still writes
  the row but mirrors the `_maybe_broadcast_event!` frame suppression.)
- **The model pass sends `analyze_run` frames with no row.** After a peak-model promotion the background pass
  re-detects unreviewed exposures with `log_event = false`: no `user_actions` row, so the frame's `id` is 0 and it
  has no `client_id` or `client_op_id`. Clients treat it as a cache update (`post_state` indices and assignment,
  and the peaks cache is invalidated because `findpeaks_skipped` is false). Reviewed exposures are never in the pass,
  so no frame carries `assignment_dropped`. See `docs/peak-model.md`.
- **Post-commit broadcast queue.** Events emitted inside the outer tx
  defer their SSE frame until commit. Each request handler has its own
  queue via `task_local_storage()`; `_flush_post_commit_broadcasts!()`
  fires on commit, `_clear_post_commit_broadcasts!()` discards on
  rollback or status ≥ 400.

---

- **Reverse proxy.** Set `proxy_buffering off` on the `/api/events`
  location in nginx, or rely on the `X-Accel-Buffering: no` header. SSE
  needs flushed-per-frame delivery.
- **Long-lived connections.** Each subscriber holds an open HTTP
  connection. Plan for connection limits (default Oxygen / HTTP.jl
  config is generous; nothing in HimalayaUI imposes a tighter cap).
- **Event log growth.** `user_actions` grows monotonically. No retention
  policy today. At lab scale (single-digit events per exposure, ~hundreds
  of exposures per experiment) this is a non-issue for years; revisit
  when an experiment crosses ~1M events.
- **Disaster recovery.** `rebuild_views_from_log!(db, exposure_id)` will
  rebuild `peak_curations` and `index_group_members` for one exposure
  from the event log. Useful if a view table is ever corrupted.
- **Pre-Plan-A assignments are NOT log-derivable.** A from-empty rebuild
  (drop `assignments`/`assignment_members`, re-fold the log) is **not**
  safe for pre-Plan-A confirmations. Those exposures carry only retired
  `index_confirmed` events (now dispatcher no-ops, `events.jl:354-362`)
  and no `assignment_add`, so their assignment exists solely because
  `migrate_assignments!` backfilled it from `index_groups`
  (`db.jl:1065-1074`). Re-folding the log silently loses every pre-Plan-A
  confirmation unless the `assignments_v1` sentinel is cleared and
  `migrate_assignments!` is re-run **first**. Post-Plan-A confirmations
  ride `assignment_add` and round-trip through the log normally.

---

## 5. Adding a new view-producing event kind

1. Add a dispatcher branch in `update_view_for_event!`. Use
   `JSON.Object` payload access (`payload.field`).
2. Make the originating route call `apply_event!` (not `log_action!`)
   with `entity_type='exposure'` so `idx_events_by_exposure` indexes it.
3. Add the kind to `rebuild_views_from_log!`'s round-trip test in
   `test_events.jl`. The property is: live `apply_event!` writes vs
   "wipe view table → fold every event" produce the same state.
4. If the dispatcher's INSERT exposes a row id the route needs, capture
   it via the `view_row_id` field on `apply_event!`'s return tuple
   instead of re-querying.
5. Frontend: if the new kind affects a query key not already handled by
   `applyRemoteToCache` (`src/lib/queue/applyRemoteToCache.ts`), add a
   branch there. See §3a for how `replayCoordinator.ts::handleRemoteEvent`
   composes own-op confirmation, optimistic rollback, and cache folding.

---

## See also

- [`PRODUCT.md`](../PRODUCT.md) and [`DESIGN.md`](../DESIGN.md) — product principles and the design system.
- `packages/HimalayaUI/src/{events,hash,server,pipeline}.jl` and
  `packages/HimalayaUI/frontend/src/lib/queue/{replayCoordinator,applyRemoteToCache}.ts`
  — the code.
