#!/usr/bin/env node
import { execFileSync, spawnSync } from "node:child_process";
import { appendFileSync, existsSync, readFileSync, rmSync } from "node:fs";
import { join, dirname } from "node:path";
import { fileURLToPath } from "node:url";

const FRONTEND = join(dirname(fileURLToPath(import.meta.url)), "..");
const STRYKER = join(FRONTEND, "node_modules", "@stryker-mutator", "core", "bin", "stryker.js");
const RESULT = join(FRONTEND, "reports", "mutation.json");
const BUDGET_MINUTES = 15;
const EXCERPT_MAX = 100;

export function isMutable(file) {
  return /^src\/.*\.tsx?$/.test(file) && !/\.stories\.tsx?$|\.d\.ts$/.test(file);
}

export function changedRanges(diff) {
  const ranges = [];
  let file;
  for (const line of diff.split("\n")) {
    const header = /^\+\+\+ (?:b\/)?(.*)$/.exec(line);
    if (header) file = header[1];
    const hunk = /^@@ -\S+ \+(\d+)(?:,(\d+))? @@/.exec(line);
    if (!hunk || !isMutable(file)) continue;
    const start = Number(hunk[1]);
    const count = Number(hunk[2] ?? 1);
    if (count > 0) ranges.push(`${file}:${start}-${start + count - 1}`);
  }
  return ranges;
}

export function lineRanges(lines) {
  const sorted = [...new Set(lines)].sort((a, b) => a - b);
  const runs = [];
  for (const n of sorted) {
    const last = runs.at(-1);
    if (last && n === last[1] + 1) last[1] = n;
    else runs.push([n, n]);
  }
  return runs.map(([a, b]) => (a === b ? `${a}` : `${a}-${b}`)).join(", ");
}

function excerpt(text) {
  const flat = text.replace(/\s+/g, " ").replaceAll("`", "'").trim();
  return flat.length > EXCERPT_MAX ? `${flat.slice(0, EXCERPT_MAX)}…` : flat;
}

function originalText(source, { start, end }) {
  const lines = source.split("\n").slice(start.line - 1, end.line);
  lines[lines.length - 1] = lines.at(-1).slice(0, end.column - 1);
  lines[0] = lines[0].slice(start.column - 1);
  return lines.join("\n");
}

function survivorRows(file, source, mutants) {
  const byLine = Map.groupBy(mutants, (m) => m.location.start.line);
  return [...byLine].sort(([a], [b]) => a - b).map(([line, group]) => {
    const [first] = group;
    const more = group.length > 1 ? ` (and ${group.length - 1} more on this line)` : "";
    return `- ${file}:${line} \`${excerpt(originalText(source, first.location))}\` → \`${excerpt(first.replacement ?? "")}\`${more}`;
  });
}

export function formatReport(result) {
  const unrun = [];
  const survived = [];
  let tested = 0;
  let caught = 0;
  for (const [file, { source, mutants }] of Object.entries(result.files)) {
    const withStatus = (...statuses) => mutants.filter((m) => statuses.includes(m.status));
    const missed = withStatus("NoCoverage");
    const alive = withStatus("Survived");
    const dead = withStatus("Killed", "Timeout");
    tested += missed.length + alive.length + dead.length;
    caught += dead.length;
    if (missed.length > 0) unrun.push(`- ${file}: ${lineRanges(missed.map((m) => m.location.start.line))}`);
    survived.push(...survivorRows(file, source, alive));
  }
  if (tested === 0) return "The changed frontend lines hold nothing to mutate.";
  const out = [`Vitest caught ${caught} of ${tested} small breakages made to the changed frontend lines.`];
  if (unrun.length > 0) out.push("", "No Vitest test runs these lines (Playwright may):", ...unrun);
  if (survived.length > 0) out.push("", "Tests run these lines but still pass when they are changed:", ...survived);
  return out.join("\n");
}

export function annotation(level, text) {
  const escaped = text.replaceAll("%", "%25").replaceAll("\r", "%0D").replaceAll("\n", "%0A");
  return `::${level} title=Mutation report::${escaped}`;
}

function publish(level, text) {
  console.log(`\n${text}`);
  if (process.env.GITHUB_ACTIONS) console.log(annotation(level, text));
  if (process.env.GITHUB_STEP_SUMMARY) appendFileSync(process.env.GITHUB_STEP_SUMMARY, `## Mutation report\n\n${text}\n`);
}

function git(...args) {
  return execFileSync("git", args, { cwd: FRONTEND, encoding: "utf8", maxBuffer: 1 << 28 });
}

function diffFromBase() {
  const base = process.env.MUTATION_BASE ?? git("merge-base", "HEAD", "origin/main").trim();
  return git("diff", "-U0", "--relative", "--no-ext-diff", "--no-color", base, "--", "src");
}

function publishFailure(why) {
  publish("warning", `No mutation report: ${why}. This says nothing about the tests.`);
  process.exitCode = 1;
}

function main() {
  const ranges = changedRanges(diffFromBase());
  if (ranges.length === 0) return publish("notice", "This change touches no frontend source lines to mutate.");
  const inFrontend = { cwd: FRONTEND, stdio: "inherit" };
  if (!existsSync(STRYKER)) execFileSync("npm", ["run", "mutation:setup"], inFrontend);
  rmSync(RESULT, { force: true });
  const run = spawnSync(process.execPath, [STRYKER, "run", "--mutate", ranges.join(",")], {
    ...inFrontend,
    timeout: BUDGET_MINUTES * 60_000,
  });
  if (run.status === 0) {
    const result = existsSync(RESULT) ? JSON.parse(readFileSync(RESULT, "utf8")) : { files: {} };
    return publish("notice", formatReport(result));
  }
  const why = run.error?.code === "ETIMEDOUT" ? `it took longer than ${BUDGET_MINUTES} minutes` : "Stryker failed, see the log";
  publishFailure(why);
}

if (process.argv[1] !== undefined && fileURLToPath(import.meta.url) === process.argv[1]) {
  try {
    main();
  } catch (error) {
    publishFailure(excerpt(String(error)));
  }
}
