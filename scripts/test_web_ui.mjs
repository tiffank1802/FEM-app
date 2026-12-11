#!/usr/bin/env node
/**
 * Headless browser test for the Slint WebAssembly UI.
 *
 * Serves build-web/ui over HTTP, opens index.html in headless Chromium, waits
 * for the WASM app to boot, asserts there are no console errors or page errors,
 * asserts the Slint canvas matches the CSS box, and writes screenshot
 * artifacts.
 *
 * When the build exports the web test hooks (FEM_BUILD_WEB_TEST_HOOKS=ON), it
 * also starts a fake fem_sidecar (scripts/fake_sidecar.py), points the page at
 * it and drives the Submit study flow: select the Results step, set the mesh
 * file, submit, then wait for the asynchronous fetch to reach the UI and assert
 * the backend, status, iterations and outputs it displays.
 *
 * With FEM_WEB_REAL_SIDECAR set to a running fem_sidecar (for example
 * http://127.0.0.1:8080), the same flow runs against the real solver instead:
 * the script checks GET /api/health first and skips with a clear message when
 * the sidecar is unavailable, then asserts the UI shows a done
 * dealii-elasticity result with a positive iteration count.
 *
 * Usage:
 *   node scripts/test_web_ui.mjs
 *   CDP_ENDPOINT=http://127.0.0.1:9222 node scripts/test_web_ui.mjs
 *   FEM_WEB_REAL_SIDECAR=http://127.0.0.1:8080 node scripts/test_web_ui.mjs
 *
 * Environment:
 *   FEM_WEB_BUILD_DIR      directory with index.html, fem_ui.js and fem_ui.wasm
 *                          (default: build-web/ui)
 *   FEM_WEB_ARTIFACT_DIR   screenshot output directory
 *                          (default: build-web/web-test-artifacts)
 *   FEM_WEB_BOOT_TIMEOUT_MS boot timeout in milliseconds (default: 120000)
 *   FEM_WEB_SUBMIT_TIMEOUT_MS timeout for the asynchronous study result
 *                          (default: 30000; 300000 in real-sidecar mode)
 *   FEM_WEB_REAL_SIDECAR   base URL of a running fem_sidecar, e.g.
 *                          http://127.0.0.1:8080: run the study scenario
 *                          against the real solver instead of the fake one
 *   CDP_ENDPOINT           connect to an already running Chrome over CDP
 *                          instead of launching a browser
 *   CHROME_PATH            executable used when launching a browser
 *   PLAYWRIGHT_CHANNEL     Playwright channel, e.g. "chrome" for system Chrome
 *   PYTHON                 interpreter that runs the fake sidecar (default: python3)
 */
import { spawn } from "node:child_process";
import { createServer } from "node:http";
import { createReadStream, existsSync, mkdirSync, statSync } from "node:fs";
import { createRequire } from "node:module";
import { extname, join, normalize, resolve, sep } from "node:path";
import { fileURLToPath } from "node:url";

const repoRoot = resolve(fileURLToPath(new URL("..", import.meta.url)));
// Real-backend mode: point the page at an already running fem_sidecar and
// assert a real solve instead of the fixed fake result.
const realSidecarUrl = (process.env.FEM_WEB_REAL_SIDECAR ?? "").replace(/\/+$/, "");
const realSidecarMode = realSidecarUrl.length > 0;
const buildDir = resolve(repoRoot, process.env.FEM_WEB_BUILD_DIR ?? "build-web/ui");
const artifactDir = resolve(
  repoRoot,
  process.env.FEM_WEB_ARTIFACT_DIR ?? "build-web/web-test-artifacts",
);
const screenshotPath = join(artifactDir, realSidecarMode ? "fem-ui-real.png" : "fem-ui.png");
const failedScreenshotPath = join(
  artifactDir,
  realSidecarMode ? "fem-ui-real-submit-failed.png" : "fem-ui-submit-failed.png",
);
const bootTimeoutMs = Number(process.env.FEM_WEB_BOOT_TIMEOUT_MS ?? 120000);
// A real solve takes longer than the fake's fixed answer: allow five minutes
// unless the caller chose a timeout.
const submitTimeoutMs = Number(
  process.env.FEM_WEB_SUBMIT_TIMEOUT_MS ?? (realSidecarMode ? 300000 : 30000),
);
const cdpEndpoint = process.env.CDP_ENDPOINT ?? "";
const python = process.env.PYTHON ?? "python3";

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

function sleep(milliseconds) {
  return new Promise((resolvePromise) => setTimeout(resolvePromise, milliseconds));
}

async function waitFor(predicate, what, timeoutMs = 10000, intervalMs = 50) {
  const deadline = Date.now() + timeoutMs;
  while (Date.now() < deadline) {
    if (await predicate()) {
      return;
    }
    await sleep(intervalMs);
  }
  fail(`timed out waiting for ${what}`);
}

/**
 * Queries GET /api/health on the real sidecar.
 *
 * Returns an empty string when it answers {"status": "ok"}, and the reason
 * otherwise: an unavailable sidecar is a skip, not a failure.
 */
async function realSidecarProblem(baseUrl) {
  try {
    const response = await fetch(`${baseUrl}/api/health`, {
      signal: AbortSignal.timeout(5000),
    });
    if (!response.ok) {
      return `GET /api/health answered HTTP ${response.status}`;
    }
    const document = await response.json();
    if (document.status !== "ok") {
      return `GET /api/health answered ${JSON.stringify(document)}`;
    }
    return "";
  } catch (error) {
    return `cannot reach ${baseUrl}: ${error.cause?.message ?? error.message}`;
  }
}

/**
 * Starts scripts/fake_sidecar.py and resolves once it prints its base URL.
 * Keeps every stdout line so the test can assert what the browser sent.
 */
function startFakeSidecar() {
  const script = join(repoRoot, "scripts", "fake_sidecar.py");
  if (!existsSync(script)) {
    fail(`missing ${script}`);
  }
  const child = spawn(python, [script], { stdio: ["ignore", "pipe", "pipe"] });
  const sidecar = { child, baseUrl: null, lines: [], stderr: "" };
  sidecar.ready = new Promise((resolvePromise, reject) => {
    let buffered = "";
    child.stdout.setEncoding("utf8");
    child.stdout.on("data", (chunk) => {
      buffered += chunk;
      for (let newline = buffered.indexOf("\n"); newline >= 0; newline = buffered.indexOf("\n")) {
        const line = buffered.slice(0, newline);
        buffered = buffered.slice(newline + 1);
        sidecar.lines.push(line);
        const match = /^listening on (http:\/\/127\.0\.0\.1:\d+)$/.exec(line);
        if (match) {
          sidecar.baseUrl = match[1];
          resolvePromise(sidecar);
        }
      }
    });
    child.stderr.setEncoding("utf8");
    child.stderr.on("data", (chunk) => {
      sidecar.stderr += chunk;
    });
    child.once("error", reject);
    child.once("exit", (code, signal) => {
      if (sidecar.baseUrl === null) {
        reject(
          new Error(
            `fake sidecar exited before reporting its port (code ${code}, signal ${signal})` +
              (sidecar.stderr ? `:\n${sidecar.stderr}` : ""),
          ),
        );
      }
    });
  });
  return sidecar;
}

async function stopFakeSidecar(sidecar) {
  if (!sidecar || sidecar.child.exitCode !== null || sidecar.child.signalCode !== null) {
    return;
  }
  const exited = new Promise((resolvePromise) => sidecar.child.once("exit", resolvePromise));
  sidecar.child.kill("SIGTERM");
  const forceKill = new Promise((resolvePromise) => {
    const timer = setTimeout(() => {
      sidecar.child.kill("SIGKILL");
      resolvePromise();
    }, 5000);
    timer.unref();
  });
  await Promise.race([exited, forceKill]);
}

/** Reads the Results panel state through the web test hook. */
function readResults(page) {
  return page.evaluate(() => {
    Module._fem_test_result();
    return Module.femTestResult;
  });
}

/** True when the build exports the hooks the browser test drives. */
function hasStudyHooks(page) {
  return page.evaluate(
    () =>
      typeof Module._fem_test_submit_study === "function" &&
      typeof Module._fem_test_seed_study === "function" &&
      typeof Module._fem_test_result === "function",
  );
}

/**
 * Drives the Submit study flow through the web test hooks and returns the
 * Results panel state once the asynchronous fetch has been applied.
 *
 * With realSidecarMode the study runs on the real fem_sidecar and the result
 * must name the deal.II elasticity backend with a positive iteration count;
 * otherwise it is checked against the fixed fake result.
 *
 * Slint draws into a canvas: the page has no DOM nor accessibility tree, so a
 * widget cannot be clicked or read. The hooks call the same Slint callbacks a
 * click emits and read the result-* properties the event loop wrote; only the
 * canvas hit-testing is bypassed (see ui/main.cc).
 */
async function submitStudy(page, sidecar) {
  if (!(await hasStudyHooks(page))) {
    console.log(
      "web ui test: study submission scenario skipped: " +
        "build with -DFEM_BUILD_WEB_TEST_HOOKS=ON to drive it",
    );
    return null;
  }

  await page.evaluate(() => Module._fem_test_select_results());
  const selected = await readResults(page);
  if (selected.details_kind !== "results") {
    fail(`the Results step was not selected: ${JSON.stringify(selected)}`);
  }
  if (selected.result_status !== "no results") {
    fail(`unexpected initial result status: ${selected.result_status}`);
  }

  const meshPath = "fixtures/3d/plate_from_step.msh";
  await page.evaluate((path) => {
    Module.femTestMeshPath = path;
    Module._fem_test_set_mesh_path();
  }, meshPath);
  const afterSetMesh = await readResults(page);
  if (afterSetMesh.details_mesh_path !== meshPath) {
    fail(`the mesh path was not stored: ${afterSetMesh.details_mesh_path}`);
  }

  // The Submit study button posts the project study, which needs materials
  // and solver parameters the window cannot edit yet.
  await page.evaluate(() => Module._fem_test_seed_study());
  await page.evaluate(() => Module._fem_test_submit_study());

  try {
    await page.waitForFunction(
      () => {
        Module._fem_test_result();
        const state = Module.femTestResult;
        return state.result_status === "done" || state.result_status === "failed";
      },
      undefined,
      { timeout: submitTimeoutMs, polling: 100 },
    );
  } catch (error) {
    const state = await readResults(page);
    const log =
      sidecar === null
        ? ""
        : `\nfake sidecar log:\n  ${sidecar.lines.join("\n  ") || "(none)"}`;
    fail(`${error.message}\nlast Results state: ${JSON.stringify(state)}${log}`);
  }

  const result = await readResults(page);
  const problems = [];
  if (result.result_status !== "done") {
    problems.push(`result status is "${result.result_status}", expected "done"`);
  }
  if (realSidecarMode) {
    if (result.result_backend !== "dealii-elasticity") {
      problems.push(
        `result backend is "${result.result_backend}", expected "dealii-elasticity"`,
      );
    }
    const iterations = Number(result.result_iterations);
    if (!Number.isInteger(iterations) || iterations <= 0) {
      problems.push(
        `result iterations are "${result.result_iterations}", expected a positive count`,
      );
    }
  } else {
    if (result.result_backend !== "fake-elasticity") {
      problems.push(`result backend is "${result.result_backend}", expected "fake-elasticity"`);
    }
    if (result.result_iterations !== "7") {
      problems.push(`result iterations are "${result.result_iterations}", expected "7"`);
    }
    const expectedOutputs = JSON.stringify(["/tmp/fem-fake/1.vtu"]);
    if (JSON.stringify(result.result_outputs) !== expectedOutputs) {
      problems.push(
        `result outputs are ${JSON.stringify(result.result_outputs)}, expected ${expectedOutputs}`,
      );
    }
  }
  if (result.result_error !== "") {
    problems.push(`result error is "${result.result_error}", expected none`);
  }
  if (result.busy) {
    problems.push("busy was not cleared after the terminal update");
  }

  if (!realSidecarMode) {
    // The POST must carry the study built from the active study, with the mesh
    // path the Set mesh file action stored.
    await waitFor(
      () => sidecar.lines.some((line) => line.startsWith("body: ") && line.includes(meshPath)),
      `the fake sidecar to receive a study with mesh_path ${meshPath}`,
    );

    // The fake stores the result by id: the GET route returns the same document.
    const storedResponse = await fetch(`${sidecar.baseUrl}/api/studies/1`);
    const stored = await storedResponse.json();
    if (storedResponse.status !== 200 || stored.backend !== "fake-elasticity") {
      problems.push(
        `GET /api/studies/1 answered ${storedResponse.status}: ${JSON.stringify(stored)}`,
      );
    }
  }

  if (problems.length > 0) {
    fail(problems.join("\n"));
  }
  console.log(
    `web ui test: study result reached the UI from the ` +
      `${realSidecarMode ? "real" : "fake"} sidecar: ` +
      `backend=${result.result_backend} status=${result.result_status} ` +
      `iterations=${result.result_iterations} outputs=${JSON.stringify(result.result_outputs)}`,
  );
  return result;
}

/**
 * Makes the sidecar unreachable and submits again: the rejected fetch must
 * surface as a failed Results state with the transport error, and clear busy.
 *
 * The requests are aborted at the network layer instead of stopping the
 * sidecar: Chrome keeps the connection alive after a successful POST and can
 * hang on a non-idempotent request to a server that just died.
 *
 * Chrome logs the aborted request as a console error; that one expected
 * network error is filtered out (and consumed) so the final
 * no-console-errors check still means "nothing unexpected".
 */
async function submitStudyUnreachable(page, apiBaseUrl, consoleErrors, failedRequests) {
  const errorsBefore = consoleErrors.length;
  const failuresBefore = failedRequests.length;
  await page.route(`${apiBaseUrl}/**`, (route) => route.abort("connectionrefused"));
  await page.evaluate(() => Module._fem_test_submit_study());
  try {
    await page.waitForFunction(
      () => {
        Module._fem_test_result();
        return Module.femTestResult.result_status === "failed";
      },
      undefined,
      { timeout: submitTimeoutMs, polling: 100 },
    );
  } catch (error) {
    const state = await readResults(page);
    fail(`${error.message}\nlast Results state: ${JSON.stringify(state)}`);
  }
  const result = await readResults(page);

  const problems = [];
  if (!result.result_error.includes("did not answer")) {
    problems.push(`result error is "${result.result_error}", expected the transport error`);
  }
  if (result.busy) {
    problems.push("busy was not cleared after the failed submission");
  }
  const unexpected = consoleErrors
    .slice(errorsBefore)
    .filter((text) => !/Failed to load resource: net::ERR_/.test(text));
  if (unexpected.length > 0) {
    problems.push(`unexpected console errors:\n  ${unexpected.join("\n  ")}`);
  }
  // Drop the expected network error: the aborted request is the point.
  consoleErrors.length = errorsBefore;

  // The aborted request must be the one we made, and it is expected: remove
  // it from the summary instead of reporting it as a stray failure.
  const aborted = failedRequests.splice(failuresBefore);
  if (!aborted.some((entry) => entry.includes(apiBaseUrl))) {
    problems.push(`the aborted sidecar request was not recorded: ${JSON.stringify(aborted)}`);
  }

  if (problems.length > 0) {
    fail(problems.join("\n"));
  }
  console.log(`web ui test: unreachable sidecar reported in the UI: "${result.result_error}"`);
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

  // Check the real sidecar before starting anything: an unavailable backend is
  // a skip with a clear message, not a test failure.
  if (realSidecarMode) {
    const problem = await realSidecarProblem(realSidecarUrl);
    if (problem !== "") {
      console.log(`web ui test: real sidecar unavailable (${problem}); skipping`);
      return;
    }
    console.log(`web ui test: real sidecar at ${realSidecarUrl} is healthy`);
  }

  const { chromium } = loadPlaywright();
  const server = await startStaticServer(buildDir);
  const { port } = server.address();
  const url = `http://127.0.0.1:${port}/index.html`;
  console.log(`web ui test: serving ${buildDir} at ${url}`);

  let sidecar = null;
  let apiBaseUrl = realSidecarUrl;
  if (!realSidecarMode) {
    sidecar = startFakeSidecar();
    await sidecar.ready;
    apiBaseUrl = sidecar.baseUrl;
    console.log(`web ui test: fake sidecar at ${apiBaseUrl}`);
  }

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
    // Read by RemoteFemService before the module starts: it points the web UI
    // at the test sidecar instead of the default 127.0.0.1:8080.
    await page.addInitScript((baseUrl) => {
      window.femApiBaseUrl = baseUrl;
    }, apiBaseUrl);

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

    // Slint sizes the canvas from the window once the WASM runtime is up, so
    // the backing store matching the CSS box (times the device pixel ratio)
    // is the observable "app booted" signal. A bare width > 0 is not enough:
    // a fresh canvas is already 300x150.
    await page.waitForFunction(
      () => {
        const canvas = document.querySelector("canvas#canvas");
        if (canvas === null) {
          return false;
        }
        const rect = canvas.getBoundingClientRect();
        const scale = window.devicePixelRatio || 1;
        return (
          rect.width > 0 &&
          rect.height > 0 &&
          Math.abs(canvas.width - rect.width * scale) <= 2 &&
          Math.abs(canvas.height - rect.height * scale) <= 2
        );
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

    console.log(
      `web ui test: canvas ${metrics.width}x${metrics.height}px ` +
        `(css ${metrics.clientWidth}x${metrics.clientHeight}px), ` +
        `WebGL: ${metrics.webgl ?? "none"}, Module.calledRun: ${metrics.moduleCalledRun}`,
    );

    await submitStudy(page, sidecar);

    // The screenshot is taken after the study so the artifact shows the
    // Results panel with the values the asynchronous fetch produced.
    await page.screenshot({ path: screenshotPath });
    if (await hasStudyHooks(page)) {
      await submitStudyUnreachable(page, apiBaseUrl, consoleErrors, failedRequests);
      await page.screenshot({ path: failedScreenshotPath });
      console.log(`web ui test: screenshot ${failedScreenshotPath}`);
    }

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
    await stopFakeSidecar(sidecar);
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
