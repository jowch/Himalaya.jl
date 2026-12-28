import { describe, it, expect } from "vitest";
import { render, screen } from "@testing-library/react";
import { PageFrame } from "../../src/components/PageFrame";
import { CheckCircle } from "../../src/ui/CheckCircle";
import { EmptyState } from "../../src/ui/EmptyState";
import { IconButton } from "../../src/ui/IconButton";
import { Kicker } from "../../src/ui/Kicker";
import { ModalShell } from "../../src/ui/ModalShell";
import { NoticePill } from "../../src/ui/NoticePill";
import { PhaseChip } from "../../src/ui/PhaseChip";

const PLACED = "placement-probe";

describe("a consumer's placement className", () => {
  it.each([
    ["PageFrame", <PageFrame width="home" className={PLACED}>x</PageFrame>, () => screen.getByTestId("page-frame")],
    ["CheckCircle", <CheckCircle checked className={PLACED} />, () => screen.getByTestId("check-circle")],
    ["EmptyState", <EmptyState title="x" className={PLACED} />, () => screen.getByTestId("empty-state")],
    ["IconButton", <IconButton label="x" className={PLACED} />, () => screen.getByRole("button", { name: "x" })],
    ["Kicker", <Kicker className={PLACED}>x</Kicker>, () => screen.getByText("x")],
    ["ModalShell", <ModalShell open onClose={() => {}} aria-label="x" className={PLACED}><button>x</button></ModalShell>, () => screen.getByRole("dialog")],
    ["NoticePill", <NoticePill tone="new" className={PLACED}>x</NoticePill>, () => screen.getByTestId("notice-pill")],
    ["PhaseChip", <PhaseChip phase="Lamellar" className={PLACED} />, () => screen.getByTestId("phase-chip")],
  ])("lands on the outer element of %s", (_name, element, outer) => {
    render(element);
    expect(outer()).toHaveClass(PLACED);
  });
});
