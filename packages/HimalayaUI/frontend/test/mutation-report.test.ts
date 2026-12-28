import { describe, it, expect } from "vitest";
import { annotation, changedRanges, formatReport, isMutable, lineRanges, type Mutant } from "../scripts/mutation-report.mjs";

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

  it("says so when nothing could be mutated", () => {
    expect(formatReport({ files: {} })).toContain("nothing to mutate");
  });
});

describe("annotation", () => {
  it("keeps the whole report on one workflow command line", () => {
    expect(annotation("notice", "50% caught\nsrc/a.ts:2")).toBe("::notice title=Mutation report::50%25 caught%0Asrc/a.ts:2");
  });
});
