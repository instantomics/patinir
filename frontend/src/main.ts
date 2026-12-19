// The page: one viewer (viewer.ts) on the project the server holds, at the place its address says.
import "./style.css";
import { get, type ProjectInfo } from "./api";
import { letters } from "./pens";
import { viewer } from "./viewer";

/** What the address asks for: after `?` (a host's own settings) and after `#` (the place). */
function wanted(): URLSearchParams {
  const out = new URLSearchParams(location.search);
  for (const [k, v] of new URLSearchParams(location.hash.replace(/^#/, ""))) out.set(k, v);
  return out;
}

async function start(): Promise<void> {
  const want = wanted();
  const theme = want.get("theme");
  if (theme === "dark" || theme === "light") document.documentElement.dataset.theme = theme;
  if (window.self !== window.top) document.documentElement.dataset.framed = "true";
  let project: ProjectInfo;
  try {
    project = await get<ProjectInfo>("project");
  } catch (error) {
    const note = document.getElementById("fig-note")!;
    note.hidden = false;
    note.textContent = error instanceof Error ? error.message : String(error);
    return;
  }
  document.title = `${project.title} · patinir`;
  await letters();
  viewer(want, project);
}
void start();
