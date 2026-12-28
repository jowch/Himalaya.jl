import { test, expect, type Locator, type Page } from "./fixtures";

const SAMPLES = ["JC001", "JC002", "JC003"].map((name, i) => ({ id: 40 + i, experiment_id: 17, display_name: name, name, notes: null, q_units: "A-1" }));
const q = Array.from({ length: 200 }, (_, i) => 0.02 + i * 0.0015);
const trace = { q, I: q.map((x) => 1 / (x * x)), sigma: q.map(() => 1) };
const peak = (id: number, at: number, source: "auto" | "manual", excluded = false) => ({ id, exposure_id: 400, q: at, intensity: 50, prominence: null, sharpness: null, source, excluded });
const CANDIDATES = [["Pn3m", 100], ["Im3m", 127.9], ["Lamellar", 60], ["Hexagonal", 75]].map(([phase, lattice_d], i) => ({
  id: i + 1, exposure_id: 400, phase, basis: 0.1, score: 0.9 - i / 10, r_squared: 0.99, lattice_d,
  status: "candidate", kind: "auto", inputs_hash: null,
  peaks: [0, 1].map((n) => ({ peak_id: 10 * i + n, ratio_position: n + 1, residual: 0, q_observed: 0.05 + 0.02 * i + 0.01 * n })),
  predicted_q: [0.05 + 0.02 * i, 0.06 + 0.02 * i],
}));
CANDIDATES[3]!.peaks = [{ peak_id: 2, ratio_position: 1, residual: 0, q_observed: 0.2 }];
const TICKED = [1, 3];

test.use({ viewport: { width: 1440, height: 900 } });

test.beforeEach(async ({ page }) => {
  await page.emulateMedia({ reducedMotion: "reduce" });
  await page.addInitScript(() => {
    localStorage.clear();
    localStorage.setItem("himalaya-ui:state", JSON.stringify({ state: { username: "alice", tutorialSeen: true }, version: 6 }));
  });
  const json = (body: unknown) => ({ status: 200, contentType: "application/json", body: JSON.stringify(body) });
  const experiment = { id: 17, name: "lipid", path: "", data_dir: "", analysis_dir: "", manifest_path: null, created_at: "", q_units: null };
  const sampleOf = (url: string) => Number(/samples\/(\d+)\//.exec(url)![1]);
  await page.route("**/api/experiments", (r) => r.fulfill(json([experiment])));
  await page.route("**/api/experiments/17", (r) => r.fulfill(json(experiment)));
  await page.route((url) => url.pathname === "/api/samples", (r) => r.fulfill(json(SAMPLES)));
  await page.route("**/api/users", (r) => r.fulfill(json([])));
  await page.route("**/api/experiments/17/bridges", (r) => r.fulfill(json([])));
  await page.route("**/api/experiments/17/compares", (r) => r.fulfill(json({ compares: [], subtractions: [] })));
  await page.route("**/api/experiments/17/problems", (r) => r.fulfill(json({ ingest_error: null, exposures: [] })));
  await page.route("**/api/label-colors", (r) => r.fulfill(json([])));
  await page.route("**/api/experiments/17/labels", (r) => r.fulfill(json([])));
  await page.route("**/api/experiments/17/scan", (r) => r.fulfill(json({ status: "complete", experiment_id: 17, changed: false })));
  await page.route(/\/api\/samples\/\d+\/call$/, (r) => r.fulfill(json({ sample_id: sampleOf(r.request().url()), state: "indexed", phase: null, call_phases: [], members: [] })));
  await page.route(/\/api\/samples\/\d+\/exposures/, (r) => {
    const id = sampleOf(r.request().url());
    return r.fulfill(json([{
      id: id * 10, sample_id: id, filename: `sample_S${id}_0_001`, kind: "file", status: null, selected: true,
      image_path: null, image_version: "", sources: [], trace_hash: null, analysis_inputs_hash: null, exposure_time: null,
      counting_time: null, transmitted_counts: null, incident_monitor: null, timestamp: null, beam_energy_ev: null, pipe_length_m: null, detector: null,
    }]));
  });
  await page.route(/\/api\/exposures\/\d+\/trace/, (r) => r.fulfill(json(trace)));
  await page.route(/\/api\/exposures\/\d+\/peaks/, (r) => r.fulfill(json([peak(1, 0.1, "auto"), peak(2, 0.2, "manual"), peak(3, 0.25, "manual", true)])));
  await page.route(/\/api\/exposures\/\d+\/indices/, (r) => r.fulfill(json(CANDIDATES)));
  await page.route(/\/api\/exposures\/\d+\/assignment/, (r) => r.fulfill(json({ exposure_id: 400, state: "indexed", members: TICKED })));
  await page.route("**/api/events", (r) => r.fulfill({ status: 200, contentType: "text/event-stream", body: "" }));
});

const settledStyle = (el: Locator, ...names: string[]): Promise<string[]> =>
  el.evaluate(async (n, wanted) => {
    await Promise.allSettled(n.getAnimations().map((a) => a.finished));
    return wanted.map((name) => getComputedStyle(n).getPropertyValue(name));
  }, names);

const token = (page: Page, name: string): Promise<string> =>
  page.evaluate((n) => {
    const probe = document.body.appendChild(document.createElement("i"));
    probe.style.transition = "none";
    probe.style.color = `var(--color-${n})`;
    const value = getComputedStyle(probe).color;
    probe.remove();
    return value;
  }, name);

const TRANSPARENT = "rgba(0, 0, 0, 0)";

test("the current sample row is semibold on one flat tint, and otherwise styled like every other row", async ({ page }) => {
  await page.goto("/experiments/17/workspace/41");
  const list = page.getByTestId("workspace-samples");
  const current = list.getByRole("button", { name: /JC002/ });
  const other = list.getByRole("button", { name: /JC001/ });
  await expect(current).toHaveAttribute("aria-current", "true");
  await expect(current).toHaveCSS("font-weight", "600");
  await expect(other).toHaveCSS("font-weight", "400");
  await expect(current).not.toHaveCSS("background-color", TRANSPARENT);
  await expect(other).toHaveCSS("background-color", TRANSPARENT);
  const shape = ["box-shadow", "border-left-width", "border-left-color", "outline-style", "padding-left", "color"];
  expect(await settledStyle(current, ...shape)).toEqual(await settledStyle(other, ...shape));
  await expect(current).toHaveCSS("box-shadow", "none");
  await expect(current).toHaveCSS("border-left-width", "0px");
});

test("a ticked choice fills its keycap, a partly ticked group outlines its own, and no row is tinted", async ({ page }) => {
  await page.goto("/experiments/17/workspace/40");
  const choices = page.getByTestId("workspace-candidates");
  const group = choices.getByTestId("workspace-bonnet-group");
  const ticked = choices.getByRole("button", { name: /Lamellar/ });
  const unticked = choices.getByRole("button", { name: /Hexagonal/ });
  await expect(ticked).toHaveAttribute("aria-pressed", "true");
  await expect(group).toHaveAttribute("aria-pressed", "mixed");
  await expect(unticked).toHaveAttribute("aria-pressed", "false");

  const restingRow = [TRANSPARENT, TRANSPARENT, "none"];
  const rowLook = (el: Locator) => settledStyle(el, "background-color", "border-left-color", "box-shadow");
  const hovered: string[][] = [];
  for (const el of [ticked, group, unticked]) {
    await page.mouse.move(0, 0);
    await expect.poll(() => rowLook(el)).toEqual(restingRow);
    await el.hover();
    await expect(el).not.toHaveCSS("background-color", TRANSPARENT);
    hovered.push(await rowLook(el));
  }
  expect(hovered[0], "a ticked row hovers like an unticked one").toEqual(hovered[2]);
  expect(hovered[1], "a partly ticked row hovers like an unticked one").toEqual(hovered[2]);

  const [accent, accentFill, onAccent, plate] = await Promise.all(["accent", "accent-fill", "on-accent", "plate"].map((name) => token(page, name)));
  const keycap = (el: Locator) => el.locator("kbd");
  await expect(keycap(ticked)).toHaveCSS("background-color", accentFill!);
  await expect(keycap(ticked)).toHaveCSS("color", onAccent!);
  await expect(keycap(group)).toHaveCSS("background-color", plate!);
  await expect(keycap(group)).toHaveCSS("border-left-color", accent!);
  await expect(keycap(unticked)).toHaveCSS("background-color", plate!);
  await expect(keycap(unticked)).not.toHaveCSS("border-left-color", accent!);
});

test("the plot's cursor is a crosshair exactly while the crosshair is drawn, and a pointer on peak markers", async ({ page }) => {
  await page.goto("/experiments/17/workspace/40");
  const plot = page.getByTestId("workspace-trace");
  const crosshair = plot.locator('[data-role="crosshair"]');
  const marker = plot.locator('[data-peak-key="auto:1"]');
  await expect(marker).toHaveCSS("cursor", "pointer");
  await expect(crosshair).toHaveCount(0);
  await expect(plot).not.toHaveCSS("cursor", "crosshair");
  await plot.hover();
  await expect(crosshair).toHaveCount(1);
  await expect(plot).toHaveCSS("cursor", "crosshair");
  const box = (await plot.boundingBox())!;
  await page.mouse.move(box.x + 2, box.y + box.height / 2);
  await expect(crosshair, "in the plot's left margin").toHaveCount(0);
  await expect(plot).not.toHaveCSS("cursor", "crosshair");
  await plot.hover();
  await expect(plot).toHaveCSS("cursor", "crosshair");
  await page.mouse.move(0, 0);
  await expect(crosshair).toHaveCount(0);
  await expect(plot).not.toHaveCSS("cursor", "crosshair");
});

test("a plain manual marker grows an outline only on a dark plot, while an excluded or claimed one always has one", async ({ page }) => {
  await page.goto("/experiments/17/workspace/40");
  const plain = page.locator('[data-peak-key="manual:2"]');
  const excluded = page.locator('[data-peak-key="manual:3"]');
  await expect(plain).toHaveCSS("stroke-width", "0px");
  await expect(excluded).toHaveCSS("stroke-width", "1px");
  await page.getByTestId("workspace-candidates").getByRole("button", { name: /Hexagonal/ }).hover();
  await expect(plain).toHaveCSS("stroke-width", "1px");
  await page.mouse.move(0, 0);
  await expect(plain).toHaveCSS("stroke-width", "0px");

  await page.emulateMedia({ colorScheme: "dark" });
  await expect(plain).toHaveCSS("stroke-width", "1px");
  await expect(plain).toHaveCSS("stroke", await token(page, "accent"));
  await expect(page.locator('[data-peak-key="auto:1"]')).toHaveCSS("stroke", "none");
});

test("[ moves the sample list off screen, and [ brings it back", async ({ page }) => {
  await page.goto("/experiments/17/workspace/40");
  const list = page.getByRole("navigation", { name: "Samples" });
  await expect(list).toBeInViewport();
  await page.keyboard.press("[");
  await expect(page.getByTestId("sample-list-handle")).toBeVisible();
  await expect(list).not.toBeInViewport();
  await page.keyboard.press("[");
  await expect(list).toBeInViewport();
});

test("the screen-reader announcement regions take no visible space", async ({ page }) => {
  await page.goto("/experiments/17/workspace/40");
  for (const id of ["live-region-polite", "live-region-assertive"]) {
    const region = page.getByTestId(id);
    await region.evaluate((el) => { el.textContent = "Announced"; });
    await expect(region).toHaveCSS("position", "absolute");
    await expect(region).toHaveCSS("overflow", "hidden");
    const box = (await region.boundingBox())!;
    expect(Math.max(box.width, box.height)).toBeLessThanOrEqual(1);
  }
});

test("the experiments home is centred and stops widening at 1080 px", async ({ page }) => {
  await page.goto("/experiments");
  const box = (await page.getByTestId("page-frame").boundingBox())!;
  expect(box.width).toBe(1080);
  const room = await page.evaluate(() => document.documentElement.clientWidth);
  expect(Math.abs(box.x - (room - box.x - box.width))).toBeLessThanOrEqual(1);
});
