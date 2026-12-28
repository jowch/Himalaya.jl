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
