#!/usr/bin/env node
/**
 * Headless browser smoke test for the Slint WebAssembly UI.
 *
 * Serves build-web/ui over HTTP, opens index.html in headless Chromium, waits
 * for the WASM app to boot, asserts there are no console errors or page errors,
 * asserts the Slint canvas exists with a non-zero size, and writes a screenshot
 * artifact.
 *
 * Usage:
 *   node scripts/test_web_ui.mjs
 *   CDP_ENDPOINT=http://127.0.0.1:9222 node scripts/test_web_ui.mjs
 *
 * Environment:
 *   FEM_WEB_BUILD_DIR      directory with index.html, fem_ui.js and fem_ui.wasm
 *                          (default: build-web/ui)
 *   FEM_WEB_ARTIFACT_DIR   screenshot output directory
 *                          (default: build-web/web-test-artifacts)
 *   FEM_WEB_BOOT_TIMEOUT_MS boot timeout in milliseconds (default: 120000)
 *   CDP_ENDPOINT           connect to an already running Chrome over CDP
 *                          instead of launching a browser
 *   CHROME_PATH            executable used when launching a browser
 *   PLAYWRIGHT_CHANNEL     Playwright channel, e.g. "chrome" for system Chrome
 */
import { createServer } from "node:http";
import { createReadStream, existsSync, mkdirSync, statSync } from "node:fs";
import { createRequire } from "node:module";
import { extname, join, normalize, resolve, sep } from "node:path";
import { fileURLToPath } from "node:url";

const repoRoot = resolve(fileURLToPath(new URL("..", import.meta.url)));
const buildDir = resolve(repoRoot, process.env.FEM_WEB_BUILD_DIR ?? "build-web/ui");
const artifactDir = resolve(
  repoRoot,
  process.env.FEM_WEB_ARTIFACT_DIR ?? "build-web/web-test-artifacts",
);
const screenshotPath = join(artifactDir, "fem-ui.png");
const bootTimeoutMs = Number(process.env.FEM_WEB_BOOT_TIMEOUT_MS ?? 120000);
const cdpEndpoint = process.env.CDP_ENDPOINT ?? "";

const MIME_TYPES = {
  ".css": "text/css; charset=utf-8",
  ".html": "text/html; charset=utf-8",
  ".js": "text/javascript; charset=utf-8",
  ".json": "application/json",
  ".mjs": "text/javascript; charset=utf-8",
  ".png": "image/png",
  ".svg": "image/svg+xml",
  ".wasm": "application/wasm",
};

/** Playwright is a dev dependency, not part of the app: find it where it is installed. */
function loadPlaywright() {
  const candidates = [
    join(repoRoot, "tooling/web-test/package.json"),
    join(repoRoot, "package.json"),
  ];
  for (const candidate of candidates) {
    if (!existsSync(candidate)) {
      continue;
    }
    try {
      return createRequire(candidate)("playwright");
    } catch {
      // Not installed next to this package.json; try the next location.
    }
  }
  throw new Error(
    "Playwright is not installed. Run: npm install --prefix tooling/web-test playwright",
  );
}

function startStaticServer(root) {
  const server = createServer((request, response) => {
    let pathname;
    try {
      pathname = decodeURIComponent(new URL(request.url, "http://localhost").pathname);
    } catch {
      response.writeHead(400).end("bad request");
      return;
    }
    if (pathname.endsWith("/")) {
      pathname += "index.html";
    }
    const file = normalize(join(root, pathname));
    if (file !== root && !file.startsWith(root + sep)) {
      response.writeHead(403).end("forbidden");
      return;
    }
    if (!existsSync(file) || !statSync(file).isFile()) {
      response.writeHead(404).end("not found");
      return;
    }
    response.writeHead(200, {
      "content-type": MIME_TYPES[extname(file)] ?? "application/octet-stream",
      "cache-control": "no-store",
    });
    createReadStream(file).pipe(response);
  });
  return new Promise((resolvePromise, reject) => {
    server.once("error", reject);
    server.listen(0, "127.0.0.1", () => resolvePromise(server));
  });
}

function fail(message) {
  throw new Error(message);
}

async function main() {
  for (const required of ["index.html", "fem_ui.js", "fem_ui.wasm"]) {
    if (!existsSync(join(buildDir, required))) {
      fail(
        `missing ${required} in ${buildDir}: build the web target first ` +
          "(emcmake cmake -S . -B build-web -DFEM_WITH_DEALII=OFF -DFEM_BUILD_WEB=ON && " +
          "cmake --build build-web --target fem_ui)",
      );
    }
  }

  const { chromium } = loadPlaywright();
  const server = await startStaticServer(buildDir);
  const { port } = server.address();
  const url = `http://127.0.0.1:${port}/index.html`;
  console.log(`web ui test: serving ${buildDir} at ${url}`);

  let browser;
  try {
    if (cdpEndpoint) {
      browser = await chromium.connectOverCDP(cdpEndpoint);
      console.log(`web ui test: connected to Chrome over CDP at ${cdpEndpoint}`);
    } else {
      const launchOptions = { headless: true };
      if (process.env.CHROME_PATH) {
        launchOptions.executablePath = process.env.CHROME_PATH;
      } else if (process.env.PLAYWRIGHT_CHANNEL) {
        launchOptions.channel = process.env.PLAYWRIGHT_CHANNEL;
      }
      browser = await chromium.launch(launchOptions);
      console.log(`web ui test: launched ${browser.version()} (headless)`);
    }

    const context = browser.contexts()[0] ?? (await browser.newContext());
    const page = await context.newPage();
    await page.setViewportSize({ width: 1280, height: 720 });

    const consoleErrors = [];
    const consoleWarnings = [];
    const pageErrors = [];
    const failedRequests = [];
    const badResponses = [];
    page.on("response", (response) => {
      if (response.status() >= 400) {
        badResponses.push(`${response.status()} ${response.url()}`);
      }
    });
    page.on("console", (message) => {
      if (message.type() === "error") {
        consoleErrors.push(message.text());
      } else if (message.type() === "warning") {
        consoleWarnings.push(message.text());
      }
    });
    page.on("pageerror", (error) => pageErrors.push(error.message));
    page.on("requestfailed", (request) => {
      failedRequests.push(`${request.url()} (${request.failure()?.errorText ?? "failed"})`);
    });

    await page.goto(url, { waitUntil: "load", timeout: bootTimeoutMs });

    // Slint sizes the canvas from the window once the WASM runtime is up, so a
    // non-zero backing store is the observable "app booted" signal.
    await page.waitForFunction(
      () => {
        const canvas = document.querySelector("canvas#canvas");
        return canvas !== null && canvas.width > 0 && canvas.height > 0;
      },
      undefined,
      { timeout: bootTimeoutMs, polling: 100 },
    );

    const metrics = await page.evaluate(() => {
      const canvas = document.querySelector("canvas#canvas");
      const rect = canvas.getBoundingClientRect();
      const gl = canvas.getContext("webgl2") ?? canvas.getContext("webgl");
      return {
        width: canvas.width,
        height: canvas.height,
        clientWidth: rect.width,
        clientHeight: rect.height,
        webgl: gl ? gl.getParameter(gl.VERSION) : null,
        moduleCalledRun: typeof Module !== "undefined" ? Boolean(Module.calledRun) : null,
      };
    });

    mkdirSync(artifactDir, { recursive: true });
    await page.screenshot({ path: screenshotPath });

    const problems = [];
    if (metrics.width <= 0 || metrics.height <= 0) {
      problems.push(`Slint canvas has zero size (${metrics.width}x${metrics.height})`);
    }
    if (consoleErrors.length > 0) {
      problems.push(`console errors:\n  ${consoleErrors.join("\n  ")}`);
    }
    if (pageErrors.length > 0) {
      problems.push(`page errors:\n  ${pageErrors.join("\n  ")}`);
    }

    console.log(
      `web ui test: canvas ${metrics.width}x${metrics.height}px ` +
        `(css ${metrics.clientWidth}x${metrics.clientHeight}px), ` +
        `WebGL: ${metrics.webgl ?? "none"}, Module.calledRun: ${metrics.moduleCalledRun}`,
    );
    if (consoleWarnings.length > 0) {
      console.log(`web ui test: ${consoleWarnings.length} console warning(s):`);
      for (const warning of consoleWarnings) {
        console.log(`  - ${warning}`);
      }
    }
    if (failedRequests.length > 0) {
      console.log(`web ui test: ${failedRequests.length} failed request(s):`);
      for (const request of failedRequests) {
        console.log(`  - ${request}`);
      }
    }
    if (badResponses.length > 0) {
      console.log(`web ui test: ${badResponses.length} HTTP error response(s):`);
      for (const response of badResponses) {
        console.log(`  - ${response}`);
      }
    }
    console.log(`web ui test: screenshot ${screenshotPath}`);

    if (problems.length > 0) {
      fail(problems.join("\n"));
    }
    console.log("web ui test: PASS (no console errors, no page errors)");
    await page.close();
  } finally {
    if (browser) {
      // Over CDP this only disconnects; a browser launched here is closed.
      await browser.close().catch(() => {});
    }
    await new Promise((resolvePromise) => {
      server.close(resolvePromise);
      // Keep-alive sockets from the browser would otherwise hold the server
      // open after the page is gone.
      server.closeAllConnections();
    });
  }
}

main().catch((error) => {
  console.error(`web ui test: FAIL\n${error.message}`);
  process.exitCode = 1;
});
