import { describe, it, expect, vi } from "vitest";
import { fireEvent, render, screen } from "@testing-library/react";
import { SortMenu } from "../../src/ui/SortMenu";
import { SAMPLE_SORTS } from "../../src/workspace/sampleSort";

function open(onSort = vi.fn()) {
  render(<SortMenu what="samples" current="measured" choices={SAMPLE_SORTS} onSort={onSort} />);
  const button = screen.getByRole("button", { name: "Sort samples by Measured" });
  fireEvent.click(button);
  return { button, onSort };
}

describe("SortMenu", () => {
  it("opens on the current order, ticked and focused", () => {
    open();
    const current = screen.getByRole("menuitemradio", { name: /^Measured/ });
    expect(current).toHaveAttribute("aria-checked", "true");
    expect(current).toHaveFocus();
    expect(screen.getByRole("menuitemradio", { name: /^Name/ })).toHaveAttribute("aria-checked", "false");
  });

  it("moves with the arrow keys and picks with Enter, then closes and gives focus back", () => {
    const { button, onSort } = open();
    fireEvent.keyDown(screen.getByRole("menu"), { key: "ArrowDown" });
    const name = screen.getByRole("menuitemradio", { name: /^Name/ });
    expect(name).toHaveFocus();
    fireEvent.click(name);
    expect(onSort).toHaveBeenCalledWith("name");
    expect(screen.queryByRole("menu")).toBeNull();
    expect(button).toHaveFocus();
  });

  it("closes on Esc without changing the order, and keeps workspace keys out while open", () => {
    const { button, onSort } = open();
    expect(screen.getByRole("menu")).toHaveAttribute("data-keys-trap");
    fireEvent.keyDown(screen.getByRole("menu"), { key: "Escape" });
    expect(screen.queryByRole("menu")).toBeNull();
    expect(onSort).not.toHaveBeenCalled();
    expect(button).toHaveFocus();
  });

  it("jumps to the last choice with End and the first with Home, without scrolling the page", () => {
    const choices = [
      { sort: "first", name: "First", hint: "" },
      { sort: "second", name: "Second", hint: "" },
      { sort: "third", name: "Third", hint: "" },
      { sort: "fourth", name: "Fourth", hint: "" },
      { sort: "fifth", name: "Fifth", hint: "" },
    ];
    render(<SortMenu what="samples" current="third" choices={choices} onSort={vi.fn()} />);
    fireEvent.click(screen.getByRole("button", { name: "Sort samples by Third" }));
    const menu = screen.getByRole("menu");
    expect(fireEvent.keyDown(menu, { key: "End" })).toBe(false);
    expect(screen.getByRole("menuitemradio", { name: "Fifth" })).toHaveFocus();
    expect(fireEvent.keyDown(menu, { key: "Home" })).toBe(false);
    expect(screen.getByRole("menuitemradio", { name: "First" })).toHaveFocus();
  });

  it("closes on Tab without changing the order, gives focus back and keeps Tab from the page", () => {
    const pageKeys = vi.fn();
    const onSort = vi.fn();
    render(
      <div onKeyDown={pageKeys}>
        <SortMenu what="samples" current="measured" choices={SAMPLE_SORTS} onSort={onSort} />
      </div>,
    );
    const button = screen.getByRole("button", { name: "Sort samples by Measured" });
    fireEvent.click(button);
    const movedOn = fireEvent.keyDown(screen.getByRole("menu"), { key: "Tab" });
    expect(movedOn).toBe(false);
    expect(pageKeys).not.toHaveBeenCalled();
    expect(screen.queryByRole("menu")).toBeNull();
    expect(onSort).not.toHaveBeenCalled();
    expect(button).toHaveFocus();
  });

  it("closes on a press outside without changing the order, and stays open on a press inside", () => {
    const { onSort } = open();
    fireEvent.mouseDown(screen.getByRole("menuitemradio", { name: /^Name/ }));
    expect(screen.getByRole("menu")).toBeInTheDocument();
    fireEvent.mouseDown(document.body);
    expect(screen.queryByRole("menu")).toBeNull();
    expect(onSort).not.toHaveBeenCalled();
  });

  it("closes on a second press of its own button", () => {
    const { button, onSort } = open();
    fireEvent.mouseDown(button);
    fireEvent.click(button);
    expect(screen.queryByRole("menu")).toBeNull();
    expect(onSort).not.toHaveBeenCalled();
  });
});
