import { defineConfig } from 'vite';

export default defineConfig({
  root: '.',
  base: './',
  build: {
    outDir: '../template_files/web/ngl_viewer',
    emptyOutDir: true,
    sourcemap: false
  },
  server: {
    port: 5173
  }
});
