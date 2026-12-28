export interface Mutant {
  mutatorName: string;
  replacement?: string;
  status: string;
  location: { start: { line: number; column: number }; end: { line: number; column: number } };
}

export interface MutationResult {
  files: Record<string, { source: string; mutants: Mutant[] }>;
}

export function isMutable(file: string): boolean;
export function changedRanges(diff: string): string[];
export function lineRanges(lines: number[]): string;
export function formatReport(result: MutationResult): string;
export function annotation(level: "notice" | "warning", text: string): string;
export function fitAnnotation(text: string): string;
export function describeChange(original: string, replacement: string): string;

export interface StrykerRun {
  status: number | null;
  error?: { code: string };
}

export interface Outcome {
  level: "notice" | "warning";
  text: string;
  exitCode: number;
}

export function outcomeOf(run: StrykerRun, result: MutationResult | undefined): Outcome;
export function report(
  diff: string,
  runStryker: (ranges: string[]) => { run: StrykerRun; result: MutationResult | undefined },
): Outcome;
