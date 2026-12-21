import assert from "node:assert/strict";
import { readFile, writeFile } from "node:fs/promises";
import { createRequire } from "node:module";
import { join, resolve } from "node:path";
import { pathToFileURL } from "node:url";

const [, , work, viewerRoot, executablePath] = process.argv;
const require = createRequire(join(resolve(viewerRoot), "molsysviewer/js/package.json"));
const { chromium } = require("playwright");
const receipt = JSON.parse(await readFile(join(work, "fixture.json"), "utf8"));
const browser = await chromium.launch({
    headless: true, executablePath,
    args: [
        "--no-sandbox", "--use-gl=angle", "--use-angle=swiftshader",
        "--enable-unsafe-swiftshader", "--renderer-process-limit=1", "--num-raster-threads=1",
    ],
    timeout: 30000,
});
const page = await browser.newPage({ viewport: { width: 1100, height: 720 } });
const errors = [];
const consoleErrors = [];
try {
    page.on("pageerror", error => errors.push(error.message));
    page.on("console", message => { if (message.type() === "error") consoleErrors.push(message.text()); });
    await page.route(/^https?:/, route => route.abort());
    await page.goto(pathToFileURL(join(resolve(work), "187l.html")).href, { waitUntil: "domcontentloaded", timeout: 35000 });
    await page.waitForFunction(
        expected => {
            const controller = window.__molsysviewerDocsController;
            const canvas = controller?.plugin.canvas3d;
            return controller?.trajectory.getTrajectoryState().frameCount === expected
                && canvas?.reprCount.value > 0 && canvas.didDraw.value > 0;
        },
        receipt.model.n_structures, { timeout: 60000 },
    );
    const samples = [];
    for (const frame of receipt.navigation_order) {
        const observed = await page.evaluate(async ({ frame, indices }) => {
            const controller = window.__molsysviewerDocsController;
            await controller.trajectory.setTrajectoryFrame(frame);
            const structure = controller.getStructureData();
            const wanted = new Set(indices);
            const found = new Map();
            for (const unit of structure.units) {
                for (const atom of unit.elements) {
                    if (wanted.has(atom)) {
                        found.set(atom, Array.from(unit.conformation.position(atom, [0, 0, 0])));
                    }
                }
            }
            return {
                atoms: structure.elementCount,
                frame: controller.trajectory.getTrajectoryState().currentFrame,
                positions: indices.map(atom => found.get(atom) ?? null),
            };
        }, { frame, indices: receipt.witness_indices });
        assert.equal(observed.atoms, receipt.model.n_atoms);
        assert.equal(observed.frame, frame);
        let maximum = 0;
        for (const [atom, expected] of receipt.xyz_angstrom[String(frame)].entries()) {
            assert.ok(observed.positions[atom], "Missing atom " + receipt.witness_indices[atom]);
            for (const [axis, value] of expected.entries()) {
                maximum = Math.max(maximum, Math.abs(value - observed.positions[atom][axis]));
            }
        }
        assert.ok(maximum < 2e-4, "Frame " + frame + " maximum coordinate error " + maximum + " Å");
        samples.push({ frame, maximum_error_angstrom: maximum, atoms: observed.atoms });
    }
    assert.deepEqual(errors, []);
    await writeFile(join(work, "viewer-receipt.json"), JSON.stringify({
        ...receipt, browser_version: browser.version(), samples, page_errors: errors,
    }, null, 2) + "\n");
    console.log(JSON.stringify({ browser: browser.version(), model: receipt.model, samples }));
} catch (error) {
    const state = await page.evaluate(() => {
        const controller = window.__molsysviewerDocsController;
        const canvas = controller?.plugin?.canvas3d;
        return {
            title: document.title, ready: document.readyState,
            trajectory: controller?.trajectory?.getTrajectoryState(),
            reprCount: canvas?.reprCount.value, draw: canvas?.didDraw.value,
            atoms: controller?.getStructureData()?.elementCount, text: document.body?.innerText.slice(0, 450),
        };
    }).catch(() => null);
    console.error(JSON.stringify({ state, errors, consoleErrors }));
    throw error;
} finally {
    await browser.close();
}
