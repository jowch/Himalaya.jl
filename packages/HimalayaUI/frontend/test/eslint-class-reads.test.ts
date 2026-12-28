import { describe, it, expect } from "vitest";
import { ESLint } from "eslint";

const eslint = new ESLint();

async function flagged(code: string, filePath = "test/Probe.test.tsx"): Promise<number> {
  const [result] = await eslint.lintText(code, { filePath });
  expect(result!.messages.filter((m) => m.ruleId !== "tests/no-class-reads")).toEqual([]);
  return result!.messages.length;
}

describe("no-class-reads lint rule", () => {
  it.each([
    'expect(row.className).toContain("font-semibold");',
    'const look = row.className; expect(look).toBe("");',
    'expect(row.classList.contains("invisible")).toBe(true);',
    'expect(row).toHaveClass("mb-2");',
    'expect(row).not.toHaveClass("mb-2");',
    'await expect(page.getByRole("row")).toContainClass("mb-2");',
    'expect(row.getAttribute("class")).toMatch(/opacity/);',
    'expect(row).toHaveAttribute("class", "mb-2");',
    'row.querySelector("span.truncate");',
    'row.querySelectorAll<HTMLElement>("span.grid > span");',
    'row.querySelector("img:not(.invisible)");',
    'row.querySelector("[data-a] .sr-only");',
    'row.closest("[class*=border]");',
    'page.locator(".truncate");',
    'page.$(".truncate");',
    'page.click(".truncate");',
    'page.locator(`[data-id="${id}"] .truncate`);',
  ])("flags %s", async (code) => {
    expect(await flagged(code)).toBe(1);
  });

  it.each([
    'expect(row).toHaveAttribute("data-tone", "danger");',
    'const a = <Kicker className="mb-2" />;',
    'row.querySelector("[data-path=\'/data/a.tif\']");',
    'row.querySelector(\'[data-file="a.tif"] > span\');',
    'page.locator(`[data-file="${name}.tif"]`);',
    'await expect(page.getByRole("row")).toHaveCSS("cursor", "crosshair");',
    'page.locator("text=frame.tif");',
  ])("allows %s", async (code) => {
    expect(await flagged(code)).toBe(0);
  });

  it("covers Playwright specs, and leaves app code alone", async () => {
    const code = 'el.classList.add("dark");';
    expect(await flagged(code, "e2e/probe.spec.ts")).toBe(1);
    expect(await flagged(code, "src/probe.ts")).toBe(0);
  });
});
