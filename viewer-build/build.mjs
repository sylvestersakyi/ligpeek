import { build } from "esbuild";
import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
const here = path.dirname(fileURLToPath(import.meta.url));
const out = path.resolve(here, "../src/ligpeek/assets");
fs.mkdirSync(out, { recursive: true });
const result = await build({
  absWorkingDir: here,
  entryPoints: ["pocket.js"],
  outfile: path.join(out, "pocket.js"),
  format: "iife",
  globalName: "MDPocket",
  bundle: true,
  minify: true,
  target: "es2020",
  legalComments: "eof",
  define: { "process.env.NODE_ENV": '"production"' },
  metafile: true,
});
const packages = new Map();
for (const input of Object.keys(result.metafile.inputs)) {
  const parts = input.split("/"),
    i = parts.lastIndexOf("node_modules");
  if (i < 0) continue;
  const count = parts[i + 1].startsWith("@") ? 3 : 2;
  const location = path.join(here, ...parts.slice(0, i + count));
  const pkg = JSON.parse(fs.readFileSync(path.join(location, "package.json")));
  packages.set(pkg.name, { location, version: pkg.version });
}
const texts = [];
for (const [name, { location, version }] of [...packages].sort(([a], [b]) => a.localeCompare(b))) {
  const licenses = fs
    .readdirSync(location)
    .filter((f) => /^(licen[cs]e|copying|notice)(\.(md|txt))?$/i.test(f));
  if (!licenses.length) throw new Error("Missing bundled license for " + name);
  texts.push(
    name +
      " " +
      version +
      "\n" +
      licenses.map((f) => fs.readFileSync(path.join(location, f), "utf8")).join("\n"),
  );
}
fs.writeFileSync(path.join(out, "third-party-notices.txt"), texts.join("\n\n"));
