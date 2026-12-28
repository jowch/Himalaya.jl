import { useState } from "react";
import type { Exposure } from "../api";
import { imageUrl } from "../workspace/model";
import { detectorLutFilter } from "../detector/detectorLut";

const DETECTOR_COLOUR = { filter: detectorLutFilter("magma") };
import { Kbd } from "./Kbd";
import { Overlay } from "./Overlay";
import { DetectorRings, type DetectorRingsView } from "./DetectorRings";

const CLOSE_KEYS = ["Escape", " "] as const;

interface Props {
  exposures: readonly Exposure[];
  currentId: number;
  caption?: string | undefined;
  onStep: (dir: 1 | -1) => void;
  onToggleDrop: (() => void) | undefined;
  selection?: { selected: boolean; toggle: () => void } | undefined;
  onClose: () => void;
  ringsOf?: ((e: Exposure) => DetectorRingsView | null) | undefined;
}

export function DetectorOverlay({ exposures, currentId, caption, onStep, onToggleDrop, selection, onClose, ringsOf }: Props): JSX.Element {
  const index = exposures.findIndex((e) => e.id === currentId);
  const current = exposures[index];
  const dropped = current?.status === "rejected";
  const ringView = current && imageUrl(current, false) ? ringsOf?.(current) ?? null : null;
  const [held, setHeld] = useState(false);
  const release = (): void => setHeld(false);
  const onKey = (key: string, repeat: boolean): boolean => {
    if (key === "ArrowRight" || key === "ArrowLeft") {
      onStep(key === "ArrowRight" ? 1 : -1);
      return true;
    }
    if ((key === "x" || key === "X") && onToggleDrop) {
      if (!repeat) onToggleDrop();
      return true;
    }
    if (key === "Enter" && selection) {
      if (!repeat) selection.toggle();
      return true;
    }
    return false;
  };
  return (
    <Overlay label="Detector image" onClose={onClose} testId="workspace-detector-big" closeKeys={CLOSE_KEYS} onKey={onKey}>
      <div className="flex flex-col items-center gap-2 p-3">
        <div
          data-testid="workspace-detector-image"
          onPointerDown={(ev) => { if (ev.button === 0) setHeld(true); }}
          onPointerUp={release}
          onPointerLeave={release}
          onPointerCancel={release}
          className="relative aspect-square w-[min(420px,80vw)] overflow-hidden rounded-[4px] bg-frame-edge"
        >
          {exposures.map((e) => {
            const src = imageUrl(e, false);
            if (!src) return null;
            const shown = e.id === currentId;
            return (
              <img
                key={e.id}
                src={src}
                alt=""
                data-exposure-id={e.id}
                aria-hidden={shown ? undefined : true}
                style={DETECTOR_COLOUR}
                className={"absolute inset-0 h-full w-full object-contain " + (shown ? (dropped ? "opacity-40" : "") : "invisible")}
              />
            );
          })}
          {ringView && !held && <DetectorRings view={ringView} fit="contain" />}
          {current && !imageUrl(current, false) && (
            <p className="absolute inset-0 m-0 flex items-center justify-center text-sm text-ink-faint">No detector image</p>
          )}
        </div>
        <p className="m-0 flex w-full items-baseline justify-between gap-3 text-sm text-ink-soft" data-testid="workspace-detector-caption">
          <span>
            {caption ?? `Image ${index + 1} of ${exposures.length}`}
            <span className="text-ink-faint"> · {current?.filename ?? "Unnamed image"}</span>
          </span>
          {dropped && <span className="font-semibold text-ink line-through">dropped</span>}
        </p>
        <p className="m-0 flex flex-wrap items-center gap-x-3 gap-y-1 text-xs text-ink-faint">
          <span><Kbd>←</Kbd> <Kbd>→</Kbd> images</span>
          {onToggleDrop && <span><Kbd>X</Kbd> {dropped ? "restore" : "drop"}</span>}
          {selection && (
            <span>
              <Kbd>Enter</Kbd>{" "}
              <span className="inline-grid">
                <span aria-hidden="true" className="invisible col-start-1 row-start-1">deselect</span>
                <span data-testid="detector-select-hint" className="col-start-1 row-start-1">{selection.selected ? "deselect" : "select"}</span>
              </span>
            </span>
          )}
          <span><Kbd>Esc</Kbd> close</span>
          <span style={{ visibility: ringView && ringView.rings.length > 0 ? "visible" : "hidden" }}>Press and hold the image to hide the rings.</span>
        </p>
      </div>
    </Overlay>
  );
}
