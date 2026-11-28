// Round labels only; spectrum coordinates and zoom bounds retain full precision.
export function formatPpmTick(value) {
  const label = value.toFixed(2);
  return label === "-0.00" ? "0.00" : label;
}

export function createPpmAxisTicks(ctx, start, end, length, maxIntervals = 6, vertical = false) {
  const labelWidth = Math.max(
    ctx.measureText(formatPpmTick(start)).width,
    ctx.measureText(formatPpmTick(end)).width
  );
  const spacing = vertical ? 24 : labelWidth + 12;
  const intervals = Math.min(maxIntervals, Math.floor(length / spacing));
  if (intervals < 1) {
    return [{ t: 0.5, label: formatPpmTick((start + end) / 2) }];
  }

  const ticks = [];
  const seen = new Set();
  for (let i = 0; i <= intervals; i++) {
    const t = i / intervals;
    const label = formatPpmTick(start + t * (end - start));
    // Avoid repeated labels when zooming into a range smaller than 0.01 ppm.
    if (!seen.has(label)) {
      ticks.push({ t, label });
      seen.add(label);
    }
  }
  return ticks;
}
