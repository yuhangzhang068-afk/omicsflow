import { defineConfig } from 'vite';
export default defineConfig({
  base: './',
  build: { outDir: 'dist', emptyOutDir: true, chunkSizeWarningLimit: 8000 },
  server: { port: 5173, proxy: { '/api': 'http://127.0.0.1:8765' } }
});
