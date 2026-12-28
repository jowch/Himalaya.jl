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
const LEAD_IN = 30;
const RUNNER_MESSAGE_LIMIT = 4096;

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

function flatten(text) {
  return text.replace(/\s+/g, " ").replaceAll("`", "'").trim();
}

function excerpt(text, from = 0) {
  const end = from + EXCERPT_MAX;
  return `${from > 0 ? "…" : ""}${text.slice(from, end)}${text.length > end ? "…" : ""}`;
}

export function describeChange(original, replacement) {
  const before = flatten(original);
  const after = flatten(replacement);
  let same = 0;
  while (same < before.length && before[same] === after[same]) same++;
  const from = same > EXCERPT_MAX / 2 ? same - LEAD_IN : 0;
  return `\`${excerpt(before, from)}\` → \`${excerpt(after, from)}\``;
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
    return `- ${file}:${line} ${describeChange(originalText(source, first.location), first.replacement ?? "")}${more}`;
  });
}

function linesOf({ location: { start, end } }) {
  return Array.from({ length: end.line - start.line + 1 }, (_, i) => start.line + i);
}

export function formatReport(result) {
  const unrun = [];
  const survived = [];
  let tested = 0;
  let caught = 0;
  let skipped = 0;
  for (const [file, { source, mutants }] of Object.entries(result.files)) {
    const withStatus = (...statuses) => mutants.filter((m) => statuses.includes(m.status));
    const missed = withStatus("NoCoverage");
    const alive = withStatus("Survived");
    const dead = withStatus("Killed", "Timeout");
    tested += missed.length + alive.length + dead.length;
    caught += dead.length;
    skipped += withStatus("Ignored").length;
    if (missed.length > 0) unrun.push(`- ${file}: ${lineRanges(missed.flatMap(linesOf))}`);
    survived.push(...survivorRows(file, source, alive));
  }
  const skippedNote = `Skipped ${skipped} possible breakages: code that runs at import, strings, \`?.\` and array literals.`;
  if (tested === 0) return skipped > 0 ? `Nothing was tested. ${skippedNote}` : "The changed frontend lines hold nothing to mutate.";
  const out = [`Vitest caught ${caught} of ${tested} small breakages made to the changed frontend lines.`];
  if (skipped > 0) out.push(skippedNote);
  if (unrun.length > 0) out.push("", "No Vitest test runs these lines (Playwright may):", ...unrun);
  if (survived.length > 0) out.push("", "Tests run these lines but still pass when they are changed:", ...survived);
  return out.join("\n");
}

export function fitAnnotation(text) {
  if (text.length <= RUNNER_MESSAGE_LIMIT) return text;
  const lines = text.split("\n");
  const rowsIn = (some) => some.filter((l) => l.startsWith("- ")).length;
  const cutAt = (n) => {
    const kept = lines.slice(0, n);
    return [...kept, "", `… and ${rowsIn(lines) - rowsIn(kept)} more rows in the job log.`].join("\n");
  };
  let n = lines.length - 1;
  while (n > 0 && cutAt(n).length > RUNNER_MESSAGE_LIMIT) n--;
  return cutAt(n);
}

export function annotation(level, text) {
  const escaped = fitAnnotation(text).replaceAll("%", "%25").replaceAll("\r", "%0D").replaceAll("\n", "%0A");
  return `::${level} title=Mutation report::${escaped}`;
}

function failure(why) {
  return { level: "warning", text: `No mutation report: ${why}. This says nothing about the tests.`, exitCode: 1 };
}

export function outcomeOf(run, result) {
  if (run.error?.code === "ETIMEDOUT") return failure(`it took longer than ${BUDGET_MINUTES} minutes`);
  if (run.status !== 0) return failure("Stryker failed, see the log");
  if (!result) return failure("Stryker wrote no result");
  return { level: "notice", text: formatReport(result), exitCode: 0 };
}

export function report(diff, runStryker) {
  const ranges = changedRanges(diff);
  if (ranges.length === 0) return { level: "notice", text: "This change touches no frontend source lines to mutate.", exitCode: 0 };
  const { run, result } = runStryker(ranges);
  return outcomeOf(run, result);
}

function publish({ level, text, exitCode }) {
  console.log(`\n${text}`);
  if (process.env.GITHUB_ACTIONS) console.log(annotation(level, text));
  if (process.env.GITHUB_STEP_SUMMARY) appendFileSync(process.env.GITHUB_STEP_SUMMARY, `## Mutation report\n\n${text}\n`);
  process.exitCode = exitCode;
}

function git(...args) {
  return execFileSync("git", args, { cwd: FRONTEND, encoding: "utf8", maxBuffer: 1 << 28 });
}

function diffFromBase() {
  const base = process.env.MUTATION_BASE ?? git("merge-base", "HEAD", "origin/main").trim();
  return git("diff", "-U0", "--relative", "--no-ext-diff", "--no-color", base, "--", "src");
}

function runStryker(ranges) {
  const inFrontend = { cwd: FRONTEND, stdio: "inherit" };
  if (!existsSync(STRYKER)) execFileSync("npm", ["run", "mutation:setup"], inFrontend);
  rmSync(RESULT, { force: true });
  const run = spawnSync(process.execPath, [STRYKER, "run", "--mutate", ranges.join(",")], {
    ...inFrontend,
    timeout: BUDGET_MINUTES * 60_000,
  });
  return { run, result: existsSync(RESULT) ? JSON.parse(readFileSync(RESULT, "utf8")) : undefined };
}

function main() {
  try {
    publish(report(diffFromBase(), runStryker));
  } catch (error) {
    publish(failure(excerpt(flatten(String(error)))));
  }
}

if (process.argv[1] !== undefined && fileURLToPath(import.meta.url) === process.argv[1]) main();
