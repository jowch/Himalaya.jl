import { describe, it, expect } from "vitest";
import {
  annotation,
  changedRanges,
  describeChange,
  fitAnnotation,
  formatReport,
  isMutable,
  lineRanges,
  outcomeOf,
  report,
  type Mutant,
} from "../scripts/mutation-report.mjs";

function mutant(line: number, status: string, from: number, to: number, replacement: string): Mutant {
  return {
    mutatorName: "ConditionalExpression",
    status,
    replacement,
    location: { start: { line, column: from }, end: { line, column: to } },
  };
}

describe("isMutable", () => {
  it("takes app source and leaves out stories, declarations, styles and tests", () => {
    expect(["src/a.ts", "src/ui/B.tsx"].every(isMutable)).toBe(true);
    expect(["src/ui/B.stories.tsx", "src/env.d.ts", "src/styles.css", "test/a.test.ts"].some(isMutable)).toBe(false);
  });
});

describe("changedRanges", () => {
  it("lists the added lines of each hunk and skips pure deletions and other files", () => {
    const diff = [
      "--- a/src/a.ts",
      "+++ b/src/a.ts",
      "@@ -3 +3 @@ function f() {",
      "@@ -10,0 +11,4 @@",
      "@@ -20,2 +24,0 @@",
      "--- a/src/gone.ts",
      "+++ /dev/null",
      "@@ -1,5 +0,0 @@",
      "--- a/src/A.stories.tsx",
      "+++ b/src/A.stories.tsx",
      "@@ -1 +1 @@",
      "--- /dev/null",
      "+++ b/src/ui/B.tsx",
      "@@ -0,0 +1,30 @@",
    ].join("\n");
    expect(changedRanges(diff)).toEqual(["src/a.ts:3-3", "src/a.ts:11-14", "src/ui/B.tsx:1-30"]);
  });
});

describe("lineRanges", () => {
  it("joins neighbouring lines in numeric order", () => {
    expect(lineRanges([10, 9, 11, 9, 2])).toBe("2, 9-11");
  });
});

describe("formatReport", () => {
  const source = "const a = x > 1;\nconst b = y < 2;\nreturn a && b;";

  it("counts what was caught and splits unrun lines from surviving changes", () => {
    const report = formatReport({
      files: {
        "src/a.ts": {
          source,
          mutants: [
            mutant(1, "Killed", 11, 16, "true"),
            mutant(1, "Timeout", 11, 16, "false"),
            mutant(2, "Survived", 11, 16, "y <= 2"),
            mutant(2, "Survived", 11, 16, "true"),
            mutant(3, "NoCoverage", 8, 14, "true"),
            mutant(3, "Ignored", 8, 14, "false"),
          ],
        },
      },
    });
    expect(report).toContain("caught 2 of 5");
    expect(report).toContain("No Vitest test runs these lines (Playwright may):\n- src/a.ts: 3");
    expect(report).toContain("- src/a.ts:2 `y < 2` → `y <= 2` (and 1 more on this line)");
    expect(report).not.toContain("src/a.ts:1");
  });

  it("reads a change that spans lines", () => {
    const spanning: Mutant = {
      mutatorName: "BlockStatement",
      status: "Survived",
      replacement: "{}",
      location: { start: { line: 1, column: 7 }, end: { line: 2, column: 8 } },
    };
    expect(formatReport({ files: { "src/a.ts": { source, mutants: [spanning] } } })).toContain("`a = x > 1; const b` → `{}`");
  });

  it("lists every line of a block no test runs", () => {
    const block: Mutant = { ...mutant(1, "NoCoverage", 1, 2, "{}"), location: { start: { line: 1, column: 1 }, end: { line: 3, column: 2 } } };
    expect(formatReport({ files: { "src/a.ts": { source, mutants: [block] } } })).toContain("- src/a.ts: 1-3");
  });

  it("says how much was skipped, and never calls a change with only skipped code empty", () => {
    const skippedOnly = formatReport({ files: { "src/a.ts": { source, mutants: [mutant(1, "Ignored", 11, 16, "true")] } } });
    expect(skippedOnly).toMatch(/^Nothing was tested\. Skipped 1 /);
    const mixed = [mutant(1, "Ignored", 11, 16, "true"), mutant(2, "Killed", 11, 16, "true")];
    expect(formatReport({ files: { "src/a.ts": { source, mutants: mixed } } })).toContain("Skipped 1 ");
  });

  it("says so when nothing could be mutated", () => {
    expect(formatReport({ files: {} })).toContain("nothing to mutate");
  });
});

describe("annotation", () => {
  it("keeps the whole report on one workflow command line", () => {
    expect(annotation("notice", "50% caught\nsrc/a.ts:2")).toBe("::notice title=Mutation report::50%25 caught%0Asrc/a.ts:2");
  });
});

describe("describeChange", () => {
  it("shows the part that differs when it lies past the cut", () => {
    const start = "a".repeat(150);
    const [before, after] = describeChange(`${start} < b`, `${start} > b`).split(" → ");
    expect(before).toContain("< b");
    expect(after).toContain("> b");
  });
});

describe("fitAnnotation", () => {
  it("cuts at a row and counts the rows it leaves out, within the runner's limit", () => {
    const rows = Array.from({ length: 80 }, (_, i) => `- src/some/longer/path/File.tsx:${i} \`a > ${i}\` → \`a >= ${i}\` ${"x".repeat(30)}`);
    const fitted = fitAnnotation(["Vitest caught 0 of 80.", "", ...rows].join("\n"));
    expect(fitted.length).toBeLessThanOrEqual(4096);
    const kept = fitted.split("\n").filter((l) => l.startsWith("- "));
    expect(kept).toEqual(rows.slice(0, kept.length));
    expect(kept.length).toBeGreaterThan(20);
    expect(fitted).toContain(`and ${80 - kept.length} more rows in the job log`);
  });

  it("leaves a short report alone", () => {
    expect(fitAnnotation("- one\n- two")).toBe("- one\n- two");
  });
});

describe("outcomeOf", () => {
  const empty = { files: {} };

  it("warns and fails when Stryker fails, even if a result exists", () => {
    const outcome = outcomeOf({ status: 1 }, empty);
    expect(outcome).toMatchObject({ level: "warning", exitCode: 1 });
    expect(outcome.text).toContain("Stryker failed");
  });

  it("warns and fails with its own words when time runs out", () => {
    const outcome = outcomeOf({ status: null, error: { code: "ETIMEDOUT" } }, undefined);
    expect(outcome).toMatchObject({ level: "warning", exitCode: 1 });
    expect(outcome.text).toContain("took longer than");
  });

  it("warns and fails when Stryker succeeds without a result", () => {
    expect(outcomeOf({ status: 0 }, undefined)).toMatchObject({ level: "warning", exitCode: 1 });
  });

  it("passes with a notice whatever the tests missed", () => {
    const files = { "src/a.ts": { source: "x > 1", mutants: [mutant(1, "Survived", 1, 6, "true")] } };
    const outcome = outcomeOf({ status: 0 }, { files });
    expect(outcome).toMatchObject({ level: "notice", exitCode: 0 });
    expect(outcome.text).toContain("src/a.ts:1");
  });
});

describe("report", () => {
  it("passes without starting Stryker when no source line changed", () => {
    const start = () => {
      throw new Error("started");
    };
    expect(report("+++ b/src/styles.css\n@@ -1 +1 @@", start)).toMatchObject({ level: "notice", exitCode: 0 });
  });

  it("hands Stryker the changed ranges", () => {
    const seen: string[][] = [];
    report("+++ b/src/a.ts\n@@ -1 +1,2 @@", (ranges) => {
      seen.push(ranges);
      return { run: { status: 0 }, result: { files: {} } };
    });
    expect(seen).toEqual([["src/a.ts:1-2"]]);
  });
});
