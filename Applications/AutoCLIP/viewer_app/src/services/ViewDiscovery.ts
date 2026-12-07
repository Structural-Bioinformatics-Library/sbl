export async function discoverViewJsonPath(): Promise<string | null> {
  // 1) URL param override: ?view=foo.json
  try {
    const url = new URL(window.location.href);
    const p = url.searchParams.get('view');
    if (p && (await isValidViewJson(p))) return p;
  } catch {}

  // 2) Probe a small set of common candidates, preferring 1.json
  const candidates = [
    '1.json',
    'view.json',
    'result.json',
    'results.json',
    'post_analysis.json',
    'analysis.json'
  ];

  for (const c of candidates) {
    try {
      if (await isValidViewJson(c)) return c;
    } catch {}
  }

  return null;
}

async function isValidViewJson(path: string): Promise<boolean> {
  try {
    // Use HEAD to avoid downloading large content when missing
    const head = await fetch(path, { method: 'HEAD', cache: 'no-cache' });
    if (!head.ok) return false;
  } catch { return false; }
  try {
    const r = await fetch(path, { cache: 'no-cache' });
    if (!r.ok) return false;
    const d = await r.json();
    // Valid if JSON parses; optionally prefer files with known view keys
    if (!d) return false;
    const hasKnownKeys = (
      Array.isArray(d.structures) ||
      Array.isArray(d.representations) ||
      Array.isArray(d.cylinders) ||
      typeof d.selections === 'object' ||
      typeof d.preferences === 'object'
    );
    return hasKnownKeys || true;
  } catch { return false; }
}
