export {};

// Minimal bootstrap that ensures NGL is available (loaded via CDN in index.html)
function getNGL(): any | null {
  const ngl = (window as any).NGL;
  if (!ngl) {
    console.error('NGL is not available on window. Ensure the CDN script is included in index.html');
    return null;
  }
  return ngl;
}

async function bootstrap() {
  if (!getNGL()) return;
  const status = document.getElementById('status');
  if (status) status.textContent = 'Viewer app initialized';
}

bootstrap();
