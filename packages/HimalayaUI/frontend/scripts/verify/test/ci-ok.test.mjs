import { test } from "node:test";
import assert from "node:assert/strict";
import { readdirSync, readFileSync } from "node:fs";
import { join, dirname } from "node:path";
import { fileURLToPath } from "node:url";

const WORKFLOWS = join(dirname(fileURLToPath(import.meta.url)), "..", "..", "..", "..", "..", "..", ".github", "workflows");
const REQUIRED_CHECK = "ci-ok";
const NEVER_BLOCKS = "(never blocks)";

function parseJobs(workflow) {
  const [, section] = workflow.split(/^jobs:[ \t]*$/m);
  assert.ok(section, "the workflow has a jobs: section");
  const jobs = [];
  for (const line of section.split("\n")) {
    if (/^\S/.test(line)) break;
    if (/^ {2}\S/.test(line)) {
      const id = line.match(/^ {2}([\w-]+):\s*$/)?.[1];
      assert.ok(id, `can't read this line as a job id: ${line}`);
      jobs.push({ id, name: id, needs: [] });
    }
    const name = line.match(/^ {4}name:\s*(.+)$/)?.[1];
    if (name) jobs.at(-1).name = name;
    if (/^ {4}needs:/.test(line)) {
      const needs = line.match(/^ {4}needs:\s*(?:\[([\w\s,-]+)\]|([\w-]+))\s*$/);
      assert.ok(needs, `write needs on one line: ${line}`);
      jobs.at(-1).needs = (needs[1] ?? needs[2]).split(",").map((id) => id.trim());
    }
  }
  return jobs;
}

function misplacedJobs(workflows) {
  const jobs = workflows.filter((text) => /\bpull_request\b/.test(text)).flatMap(parseJobs);
  const required = jobs.find((job) => job.id === REQUIRED_CHECK);
  assert.ok(required, `a pull request workflow has a ${REQUIRED_CHECK} job`);
  const checked = jobs.filter((job) => job !== required);
  return {
    missing: checked.filter((job) => !job.name.includes(NEVER_BLOCKS) && !required.needs.includes(job.id)).map((job) => job.id),
    blocking: checked.filter((job) => job.name.includes(NEVER_BLOCKS) && required.needs.includes(job.id)).map((job) => job.id),
  };
}

const workflow = (needs, trial = "Trial (never blocks)") => `on:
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
    needs: ${needs}
`;

test("a job outside ci-ok is reported unless its name says it never blocks", () => {
  assert.deepEqual(misplacedJobs([workflow("[core]")]), { missing: [], blocking: [] });
  assert.deepEqual(misplacedJobs([workflow("core")]), { missing: [], blocking: [] });
  assert.deepEqual(misplacedJobs([workflow("[core]", "Trial")]), { missing: ["trial"], blocking: [] });
  assert.deepEqual(misplacedJobs([workflow("[core, trial]")]), { missing: [], blocking: ["trial"] });
});

test("a job in another pull request workflow is reported, and a scheduled one is not", () => {
  const other = (trigger) => `on:\n  ${trigger}:\n\njobs:\n  extra:\n    name: Extra\n`;
  assert.deepEqual(misplacedJobs([workflow("[core]"), other("pull_request")]).missing, ["extra"]);
  assert.deepEqual(misplacedJobs([workflow("[core]"), other("schedule")]).missing, []);
});

test("a workflow this test can't read fails instead of passing", () => {
  assert.throws(() => misplacedJobs([workflow("[core]").replace("  trial:", '  "trial":')]), /job id/);
  assert.throws(() => misplacedJobs([workflow("\n      - core")]), /one line/);
});

test("CI ok, the only check a merge requires, waits for every job", () => {
  const files = readdirSync(WORKFLOWS).filter((file) => /\.ya?ml$/.test(file));
  const { missing, blocking } = misplacedJobs(files.map((file) => readFileSync(join(WORKFLOWS, file), "utf8")));
  assert.deepEqual(missing, [], `add to the needs of ${REQUIRED_CHECK} in ci.yml, or put "${NEVER_BLOCKS}" in the job's name`);
  assert.deepEqual(blocking, [], `named "${NEVER_BLOCKS}" but in the needs of ${REQUIRED_CHECK}`);
});
