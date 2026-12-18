import { defineConfig } from "vite";
import { fileURLToPath, URL } from "node:url";

export default defineConfig({
  // the page finds its files beside itself, so a host may mount it under any path
  base: "./",
  build: {
    outDir: fileURLToPath(new URL("../src/patinir/web", import.meta.url)),
    assetsDir: "assets",
    emptyOutDir: true,
    rollupOptions: {
      output: {
        entryFileNames: "assets/patinir-[hash].js",
        assetFileNames: "assets/patinir-[hash][extname]",
        chunkFileNames: "assets/patinir-[hash].js",
      },
    },
  },
  server: { proxy: { "/api": "http://127.0.0.1:8765" } },
});
