import { test } from "node:test";
import assert from "node:assert/strict";
import { readdirSync, readFileSync } from "node:fs";
import { join, dirname } from "node:path";
import { fileURLToPath } from "node:url";

const WORKFLOWS = join(dirname(fileURLToPath(import.meta.url)), "..", "..", "..", "..", "..", "..", ".github", "workflows");
const PR_WORKFLOW = "ci.yml";
const REQUIRED_JOB = "ci-ok";
const NEVER_BLOCKS = "(never blocks)";

function parseJobs(workflow) {
  const [, section = ""] = workflow.split(/^jobs:[ \t]*$/m);
  const jobs = [];
  for (const line of section.split("\n")) {
    if (/^\S/.test(line)) break;
    if (/^ {2}\S/.test(line)) {
      const id = line.match(/^ {2}([\w-]+):\s*$/)?.[1];
      assert.ok(id, `can't read this line as a job id: ${line}`);
      jobs.push({ id, name: id, needs: [] });
    }
    const [, key, value] = line.match(/^ {4}(name|if|needs):(.*)$/) ?? [];
    if (key === "name") jobs.at(-1).name = value.replace(/\s#.*$/, "").trim();
    if (key === "if") jobs.at(-1).if = value.trim();
    if (key === "needs") {
      const needs = value.match(/^\s*(?:\[([\w\s,-]+)\]|([\w-]+))\s*$/);
      assert.ok(needs, `write needs on one line: ${line}`);
      jobs.at(-1).needs = (needs[1] ?? needs[2]).split(",").map((id) => id.trim());
    }
  }
  return jobs;
}

function mergeGateProblems(workflow) {
  const jobs = parseJobs(workflow);
  const gate = jobs.find((job) => job.id === REQUIRED_JOB);
  assert.ok(gate, `can't find the ${REQUIRED_JOB} job, indented by two spaces`);
  const problems = [];
  if (gate.if !== "always()") problems.push(`${REQUIRED_JOB} needs "if: always()", because GitHub counts a skipped check as passed`);
  for (const job of jobs.filter((job) => job !== gate)) {
    const neverBlocks = job.name.includes(NEVER_BLOCKS);
    const awaited = gate.needs.includes(job.id);
    if (!awaited && !neverBlocks) problems.push(`${job.id}: add it to the needs of ${REQUIRED_JOB}, or put "${NEVER_BLOCKS}" in its name`);
    if (awaited && neverBlocks) problems.push(`${job.id}: named "${NEVER_BLOCKS}" but in the needs of ${REQUIRED_JOB}`);
  }
  return problems;
}

function strayWorkflows(workflows) {
  return Object.keys(workflows).filter((file) => file !== PR_WORKFLOW && workflows[file].includes("pull_request"));
}

const workflow = ({ needs = "[core]", trial = "Trial (never blocks)", condition = "always()" } = {}) => `on:
  pull_request:

jobs:
  core:
    name: Julia core
    steps:
      - name: Test

  trial:
    name: ${trial}

  ci-ok:
    name: CI ok
    if: ${condition}
    needs: ${needs}
`;

test("a job that ci-ok doesn't wait for is reported unless its name says it never blocks", () => {
  assert.deepEqual(mergeGateProblems(workflow()), []);
  assert.deepEqual(mergeGateProblems(workflow({ needs: "core" })), []);
  assert.match(mergeGateProblems(workflow({ trial: "Trial" })).join(), /^trial: add it/);
  assert.match(mergeGateProblems(workflow({ trial: "Trial # (never blocks)" })).join(), /^trial: add it/);
  assert.match(mergeGateProblems(workflow({ needs: "[core, trial]" })).join(), /^trial: named/);
});

test("a ci-ok that can be skipped is reported", () => {
  assert.match(mergeGateProblems(workflow({ condition: "success()" })).join(), /always\(\)/);
  assert.match(mergeGateProblems(workflow().replace(/ {4}if: .*\n/, "")).join(), /always\(\)/);
});

test("a workflow this test can't read fails instead of passing", () => {
  assert.throws(() => mergeGateProblems(workflow().replace("  trial:", '  "trial":')), /job id/);
  assert.throws(() => mergeGateProblems(workflow({ needs: "\n      - core" })), /one line/);
  assert.throws(() => mergeGateProblems(workflow().replace(/^ +/gm, "$&$&")), /can't find the ci-ok job/);
});

test("any other workflow that runs on pull requests is reported, whatever its jobs look like", () => {
  const other = (trigger) => `on:\n    ${trigger}:\n\njobs:\n    core:\n        name: Julia core\n`;
  const files = { "ci.yml": workflow(), "a.yml": other("pull_request"), "b.yml": other("pull_request_target"), "c.yml": other("schedule") };
  assert.deepEqual(strayWorkflows(files), ["a.yml", "b.yml"]);
});

test("CI ok, the only check a merge requires, waits for every pull request job", () => {
  const files = readdirSync(WORKFLOWS).filter((file) => /\.ya?ml$/.test(file));
  const workflows = Object.fromEntries(files.map((file) => [file, readFileSync(join(WORKFLOWS, file), "utf8")]));
  assert.deepEqual(mergeGateProblems(workflows[PR_WORKFLOW]), []);
  assert.deepEqual(strayWorkflows(workflows), [], `move these jobs into ${PR_WORKFLOW}: ${REQUIRED_JOB} can't wait for another workflow`);
});
