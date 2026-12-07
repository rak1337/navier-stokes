#!/usr/bin/env node
// Writes <outDir>/version.json for the in-app "new version" notice.
// Usage: node scripts/write-version.mjs <outDir> [version]
// Version comes from the argument, else package.json, else Cargo.toml, else "0.0.0".
import { existsSync, readFileSync, writeFileSync, mkdirSync } from "node:fs";
import { execSync } from "node:child_process";
import { join } from "node:path";

const out = process.argv[2] || "dist";
let version = process.argv[3];

if (!version && existsSync("package.json")) {
  version = JSON.parse(readFileSync("package.json", "utf8")).version;
}
if (!version && existsSync("Cargo.toml")) {
  version = readFileSync("Cargo.toml", "utf8").match(/^version\s*=\s*"([^"]+)"/m)?.[1];
}
version ||= "0.0.0";

let commit =
  process.env.WORKERS_CI_COMMIT_SHA || process.env.GITHUB_SHA || process.env.CF_PAGES_COMMIT_SHA || "";
if (!commit) {
  try {
    commit = execSync("git rev-parse HEAD", { stdio: ["ignore", "pipe", "ignore"] }).toString().trim();
  } catch {}
}

const builtAt = new Date().toISOString();
const info = { version, commit: commit.slice(0, 12), builtAt, build: `${version}+${commit.slice(0, 12) || builtAt}` };

mkdirSync(out, { recursive: true });
writeFileSync(join(out, "version.json"), JSON.stringify(info, null, 2) + "\n");
console.log(`version.json: ${info.build}`);
