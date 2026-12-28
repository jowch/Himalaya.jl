import { describe, it, expect } from "vitest";
import { render, screen } from "@testing-library/react";
import { PageFrame } from "../../src/components/PageFrame";

describe("PageFrame", () => {
  it("renders its children", () => {
    render(<PageFrame width="home"><p>body</p></PageFrame>);
    expect(screen.getByTestId("page-frame")).toHaveTextContent("body");
  });
});
