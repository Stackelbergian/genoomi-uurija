"""Kohalik käsureavaba veebiliides 127.0.0.1 (v4.0 puhas geneetika, 0 välissõltuvust):
  - GET  /            : peavaade (drag-and-drop DNA-faili üleslaadimine, failivalija, raportivaatur)
  - GET  /api/status  : taustatöö olek + logi + browse_available lipp
  - POST /api/run     : käivitab analüsaatori alamkäsud
  - POST /api/browse  : kohalik faili/kaustavalija (stdlib tkinter.filedialog, turvaliselt välja lülitatud ilma GUI-ta)
  - POST /api/upload  : kohalik faili vastuvõtt 127.0.0.1 kaudu ajutisse kausta (väljaspool Git-i)
  - GET  /out/*       : genereeritud raportite serveerimine
"""
from __future__ import annotations

import html
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import urllib.parse
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any, Optional

from . import __version__


def _check_tkinter_available() -> bool:
    if importlib.util.find_spec("tkinter") is None:
        return False
    if sys.platform.startswith("linux") and not os.environ.get("DISPLAY") and not os.environ.get("WAYLAND_DISPLAY"):
        return False
    return True


def _run_tk_dialog(mode: str = "file", title: str = "Select file") -> tuple[bool, str]:
    """Avab native OS faili/kaustavalija eraldi Pythoni alamprotsessis (et Tk töötaks oma pealõimes)."""
    if not _check_tkinter_available():
        return False, "GUI file dialog unavailable in this environment"
    code = (
        "import sys, tkinter as tk\n"
        "from tkinter import filedialog\n"
        "root = tk.Tk(); root.withdraw(); root.attributes('-topmost', True)\n"
        "mode, title = sys.argv[1], sys.argv[2]\n"
        "p = filedialog.askdirectory(title=title) if mode == 'dir' else filedialog.askopenfilename(title=title)\n"
        "root.destroy()\n"
        "print(p or '')\n"
    )
    try:
        res = subprocess.run(
            [sys.executable, "-c", code, mode, title],
            capture_output=True, text=True, timeout=180,
        )
        if res.returncode != 0:
            return False, (res.stderr or "Dialog failed").strip()[:200]
        return True, res.stdout.strip()
    except Exception as exc:
        return False, str(exc)


_UI_SCRIPT = r"""
let wasRunning = false;
const UI_CFG = __UI_CFG__;

function loadFrame(url){
  document.getElementById('view').src = url + '?t=' + Date.now();
}

async function browseInto(inputId, mode, title){
  try {
    const r = await fetch('/api/browse', {
      method: 'POST',
      headers: {'Content-Type': 'application/json'},
      body: JSON.stringify({mode, title})
    });
    const j = await r.json();
    if(j.ok && j.path) document.getElementById(inputId).value = j.path;
    else if(!j.ok && j.error) alert(j.error);
  } catch(e){
    alert(String(e));
  }
}

async function uploadFile(file, targetId, statusId){
  if(!file) return;
  const stEl = document.getElementById(statusId);
  if(stEl) stEl.textContent = UI_CFG.uploading + ' ' + file.name + '...';
  try {
    const r = await fetch('/api/upload?filename=' + encodeURIComponent(file.name), {
      method: 'POST',
      headers: {'Content-Type': 'application/octet-stream'},
      body: file
    });
    const j = await r.json();
    if(j.ok && j.path){
      document.getElementById(targetId).value = j.path;
      if(stEl) stEl.textContent = '✓ ' + j.filename + ' (' + Math.round(j.size / 1024) + ' KB)';
    } else {
      if(stEl) stEl.textContent = '✗ ' + (j.error || 'Upload error');
    }
  } catch(e){
    if(stEl) stEl.textContent = '✗ ' + String(e);
  }
}

function wireDropzone(zoneId, fileInputId, targetId, statusId){
  const z = document.getElementById(zoneId);
  const fi = document.getElementById(fileInputId);
  if(!z || !fi) return;
  z.addEventListener('click', function(){ fi.click(); });
  fi.addEventListener('change', function(){ if(fi.files && fi.files[0]) uploadFile(fi.files[0], targetId, statusId); });
  z.addEventListener('dragover', function(ev){ ev.preventDefault(); z.classList.add('drag'); });
  z.addEventListener('dragleave', function(){ z.classList.remove('drag'); });
  z.addEventListener('drop', function(ev){
    ev.preventDefault();
    z.classList.remove('drag');
    if(ev.dataTransfer && ev.dataTransfer.files && ev.dataTransfer.files[0]){
      uploadFile(ev.dataTransfer.files[0], targetId, statusId);
    }
  });
}

async function runCmd(action){
  const body = {
    action,
    vcf: document.getElementById('vcf').value,
    sample: document.getElementById('sample').value,
    imp: document.getElementById('imp').value,
    build: document.getElementById('build').value,
    lang: document.getElementById('lang').value,
    pgs_ids: document.getElementById('pgs_ids').value,
    filter: document.getElementById('filter').value,
    vcf2: document.getElementById('vcf2').value,
    cmp_pgs: document.getElementById('cmp_pgs') ? document.getElementById('cmp_pgs').checked : false
  };
  const r = await fetch('/api/run', {method: 'POST', headers: {'Content-Type': 'application/json'}, body: JSON.stringify(body)});
  const j = await r.json();
  if(!j.ok) alert(j.error || 'Error');
  poll();
}

async function poll(){
  try {
    const r = await fetch('/api/status');
    const s = await r.json();
    const pre = document.getElementById('log');
    pre.textContent = s.log;
    pre.scrollTop = pre.scrollHeight;
    document.getElementById('st').textContent = s.running ? UI_CFG.stRun : (s.exit_code === 0 ? UI_CFG.stOk : (s.exit_code == null ? UI_CFG.stReady : UI_CFG.stErr + ' (' + s.exit_code + ')'));
    document.querySelectorAll('button').forEach(function(b){ if(b.closest('.btns')) b.disabled = s.running; });
    if(wasRunning && !s.running && s.exit_code === 0){
      if(s.last_cmd.includes('compare')) loadFrame('/out/vordlus_raport.html');
      else if(s.last_cmd.includes('pgx')) loadFrame('/out/pgx_ravimikaart.html');
      else loadFrame('/out/raport.html');
    }
    wasRunning = s.running;
  } catch(e){}
}

wireDropzone('drop1', 'file1', 'vcf', 'upSt1');
setInterval(poll, 1200);
poll();
"""


def run_local_ui_server(
    script_path: Optional[Path],
    default_vcf: Optional[Path],
    default_imp: Optional[Path],
    default_out: Path,
    port: int = 8765,
    open_browser: bool = True,
    default_lang: str = "et",
) -> None:
    """Käivitab kohaliku 127.0.0.1 veebiliidese v4, mis juhib genoomi-uurija alamkäske."""
    en = (default_lang == "en")
    browse_ok = _check_tkinter_available()
    upload_dir = Path(tempfile.mkdtemp(prefix="genoomi_uurija_upload_"))
    state: dict[str, Any] = {
        "running": False,
        "last_cmd": "",
        "exit_code": None,
        "browse_available": browse_ok,
        "log": ("Ready. Choose an action on the left.\n" if en else "Valmis. Vali tegevus vasakult.\n"),
    }
    lock = threading.Lock()

    def run_job(args_list: list[str]) -> None:
        with lock:
            state["running"] = True
            state["last_cmd"] = " ".join(args_list)
            state["exit_code"] = None
            state["log"] = f"$ genoomi-uurija {' '.join(args_list)}\n\n"
        try:
            if script_path and Path(script_path).exists():
                cmd_exec = [sys.executable, "-u", str(script_path), *args_list]
            else:
                cmd_exec = [sys.executable, "-u", "-m", "genoomi_uurija.cli", *args_list]
            proc = subprocess.Popen(
                cmd_exec,
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace",
            )
            assert proc.stdout is not None
            for line in proc.stdout:
                with lock:
                    state["log"] += line
            rc = proc.wait()
            with lock:
                state["exit_code"] = rc
        except Exception as exc:
            with lock:
                state["log"] += f"\n[VIGA] {exc}\n"
                state["exit_code"] = 1
        finally:
            with lock:
                state["running"] = False

    def _browse_btn(target: str, mode: str, title: str) -> str:
        if not browse_ok:
            return ""
        lbl = "Browse" if en else "Vali..."
        return f'<button type="button" class="btn-inline" onclick="browseInto(\'{target}\',\'{mode}\',\'{html.escape(title)}\')">{lbl}</button>'

    ui_cfg = {
        "uploading": "Uploading" if en else "Laen üles",
        "stRun": "⏳ Running..." if en else "⏳ Töötab...",
        "stOk": "✅ Done" if en else "✅ Valmis",
        "stReady": "Ready" if en else "Valmis",
        "stErr": "❌ Error" if en else "❌ Viga",
    }
    script_tag = "<script>" + _UI_SCRIPT.replace("__UI_CFG__", json.dumps(ui_cfg, ensure_ascii=False)) + "</script>"

    index_html = f"""<!doctype html><html lang="{default_lang}"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{"Genome Analyzer v4.0 · Local Web UI" if en else "Genoomi-uurija v4.0 · Kohalik Veebiliides"}</title>
<style>
:root{{--bg:#f8fafc;--card:#fff;--fg:#0f172a;--muted:#475569;--bdr:#cbd5e1;--pri:#2563eb;--ok:#16a34a;--err:#dc2626;--code:#0f172a;--codefg:#e2e8f0;}}
@media(prefers-color-scheme:dark){{:root{{--bg:#0b1120;--card:#1e293b;--fg:#f1f5f9;--muted:#94a3b8;--bdr:#334155;--pri:#3b82f6;--ok:#22c55e;--err:#ef4444;--code:#020617;--codefg:#e2e8f0;}}}}
*{{box-sizing:border-box}} body{{margin:0;background:var(--bg);color:var(--fg);font:14px/1.45 system-ui,sans-serif}}
.layout{{display:grid;grid-template-columns:390px 1fr;min-height:100vh}}
.side{{background:var(--card);border-right:1px solid var(--bdr);padding:16px;overflow-y:auto}}
.main{{padding:16px;display:flex;flex-direction:column;gap:12px}}
h1{{font-size:18px;margin:0 0 4px}} h2{{font-size:12.5px;text-transform:uppercase;color:var(--muted);margin:14px 0 6px}}
label{{display:block;font-size:12px;color:var(--muted);margin:6px 0 2px}}
input,select{{width:100%;padding:7px 9px;border:1px solid var(--bdr);border-radius:7px;background:var(--bg);color:var(--fg);font:12.5px inherit}}
.row-inp{{display:flex;gap:6px}} .row-inp input{{flex:1}}
.btn-inline{{padding:6px 9px;white-space:nowrap;flex:none}}
.dropzone{{margin-top:6px;padding:10px;border:1.5px dashed var(--bdr);border-radius:8px;text-align:center;font-size:12px;color:var(--muted);cursor:pointer;background:var(--bg)}}
.dropzone.drag,.dropzone:hover{{border-color:var(--pri);color:var(--pri)}}
.btns{{display:grid;grid-template-columns:1fr 1fr;gap:7px;margin-top:8px}}
button{{padding:8px 10px;border:1px solid var(--bdr);border-radius:7px;background:var(--bg);color:var(--fg);cursor:pointer;font:600 12.5px inherit}}
button:hover{{border-color:var(--pri)}} button.pri{{background:var(--pri);color:#fff;border-color:var(--pri);grid-column:span 2}}
button:disabled{{opacity:.5;cursor:not-allowed}}
.tabs{{display:flex;flex-wrap:wrap;gap:8px;align-items:center}}
.tabs a,.tabs button{{padding:6px 12px;border-radius:7px;border:1px solid var(--bdr);background:var(--card);color:var(--fg);text-decoration:none;font-size:12.5px}}
pre{{margin:0;padding:12px;background:var(--code);color:var(--codefg);border-radius:9px;font:12px/1.4 ui-monospace,Consolas,monospace;height:200px;overflow:auto}}
iframe{{flex:1;min-height:540px;border:1px solid var(--bdr);border-radius:9px;background:#fff}}
.status{{font-size:12px;font-weight:600}} .sub-msg{{font-size:11.5px;color:var(--muted);margin-top:4px}}
</style></head><body>
<div class="layout">
  <div class="side">
    <h1>{"Genome Analyzer v" + __version__ if en else "Genoomi-uurija v" + __version__}</h1>
    <div style="font-size:12px;color:var(--muted)">{"100% local pure-DNA analysis (127.0.0.1) · data never leaves your PC" if en else "100% kohalik DNA-analüüs (127.0.0.1) · andmed ei lahku arvutist"}</div>
    <h2>{"Files &amp; Settings" if en else "Failid ja seaded"}</h2>
    <label>{"DNA file (VCF, 23andMe, MyHeritage, AncestryDNA, .zip)" if en else "DNA fail (VCF, 23andMe, MyHeritage, AncestryDNA, .zip)"}</label>
    <div class="row-inp">
      <input id="vcf" value="{html.escape(str(default_vcf) if default_vcf else '')}" placeholder="C:\\path\\genome.vcf.gz / 23andme.txt / myheritage.csv">
      {_browse_btn("vcf", "file", "Select DNA file" if en else "Vali DNA fail")}
    </div>
    <div id="drop1" class="dropzone">{"Drop DNA file here or click to load locally (127.0.0.1)" if en else "Lohista DNA-fail siia või klõpsa kohalikuks laadimiseks (127.0.0.1)"}</div>
    <input id="file1" type="file" style="display:none">
    <div id="upSt1" class="sub-msg"></div>

    <label>{"Multi-sample VCF --sample (optional)" if en else "Mitme prooviga VCF --sample (valikuline)"}</label>
    <input id="sample" placeholder="{"Blank = first VCF sample" if en else "Tühi = esimene VCF proov"}">

    <label>{"Imputed directory (optional, GRCh37 or GRCh38)" if en else "Imputeeritud kaust (valikuline, GRCh37 või GRCh38)"}</label>
    <div class="row-inp">
      <input id="imp" value="{html.escape(str(default_imp) if default_imp else '')}" placeholder="imputed_beagle">
      {_browse_btn("imp", "dir", "Select imputed directory" if en else "Vali imputeeritud kaust")}
    </div>

    <label>{"Genome build" if en else "Genoomi versioon"}</label>
    <select id="build"><option value="auto">Auto</option><option value="grch37">GRCh37 / hg19</option><option value="grch38">GRCh38 / hg38</option></select>
    <label>{"Report language / Keel" if en else "Raporti keel / Language"}</label>
    <select id="lang"><option value="et" {"" if en else "selected"}>Eesti (ET)</option><option value="en" {"selected" if en else ""}>English (EN)</option></select>

    <label>{"Optional PGS IDs (e.g. PGS012581,PGS002274)" if en else "Valikuline PGS ID filter (nt PGS012581,PGS002274)"}</label>
    <input id="pgs_ids" placeholder="{"Blank = all 49 models" if en else "Tühi = kõik 49 mudelit"}">
    <label>{"Organ system or gene (for panels)" if en else "Elundkond või geen (paneelidele)"}</label>
    <input id="filter" placeholder="{"e.g. APOE, INS, HLA or CYP2C19" if en else "nt neurodegeneratsioon, isiksusejooned_ocean või APOE"}">
    <h2>{"Run Analysis" if en else "Käivita analüüs"}</h2>
    <div class="btns">
      <button class="pri" onclick="runCmd('all')">▶ {"Run ALL (offline)" if en else "Käivita KÕIK (offline)"}</button>
      <button onclick="runCmd('qc')">QC &amp; ROH</button>
      <button onclick="runCmd('panels')">{"17 Systems" if en else "17 Elundkonda"}</button>
      <button onclick="runCmd('pgs')">{"49 PGS + HLA" if en else "49 PGS + HLA"}</button>
      <button onclick="runCmd('pgx')">{"CPIC v2 Card" if en else "CPIC v2 Ravimikaart"}</button>
      <button onclick="runCmd('clinvar')">{"ClinVar Screen" if en else "ClinVar sõel"}</button>
      <button onclick="runCmd('ancestry')">{"Ancestry v2" if en else "Päritolu v2"}</button>
      <button onclick="runCmd('export_23')">23andMe ZIP</button>
      <button onclick="runCmd('update_cv')">{"Update ClinVar" if en else "Uuenda ClinVar"}</button>
    </div>
    <h2>{"Compare 2 Genomes (Couple / Family)" if en else "Võrdle 2 genoomi (pere / partner)"}</h2>
    <label>{"2nd genome file (VCF / 23andMe / MyHeritage / Ancestry)" if en else "2. genoomi fail (VCF / 23andMe / MyHeritage / Ancestry)"}</label>
    <div class="row-inp">
      <input id="vcf2" placeholder="C:\\path\\second_genome.txt">
      {_browse_btn("vcf2", "file", "Select 2nd genome file" if en else "Vali 2. genoomi fail")}
    </div>
    <label style="display:flex;align-items:center;gap:6px;margin-top:6px"><input id="cmp_pgs" type="checkbox" style="width:auto"> {"Include side-by-side PGS comparison (--pgs)" if en else "Kaasa PGS skooride kõrvutus (--pgs)"}</label>
    <div class="btns"><button class="pri" onclick="runCmd('compare')">{"Compare Genome 1 &amp; 2 (+ ClinVar Carrier Screen)" if en else "Võrdle 1. ja 2. genoomi (+ ClinVar kandlussõel)"}</button></div>
  </div>
  <div class="main">
    <div class="tabs">
      <span id="st" class="status">{"Ready" if en else "Valmis"}</span>
      <button onclick="loadFrame('/out/raport.html')">{"Full Report" if en else "Täisraport"}</button>
      <button onclick="loadFrame('/out/pgx_ravimikaart.html')">{"CPIC v2 Card" if en else "CPIC v2 Ravimikaart"}</button>
      <button onclick="loadFrame('/out/vordlus_raport.html')">{"Comparison" if en else "Võrdlusraport"}</button>
      <a href="/out/raport.html" target="_blank">{"Open in new tab ↗" if en else "Ava uuel vahelehel ↗"}</a>
    </div>
    <pre id="log">{"Loading..." if en else "Laadin..."}</pre>
    <iframe id="view" src="/out/raport.html"></iframe>
  </div>
</div>
{script_tag}
</body></html>"""

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, fmt, *args):
            return

        def _send(self, code: int, body: bytes, ctype: str):
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def _send_json(self, code: int, obj: Any):
            self._send(code, json.dumps(obj, ensure_ascii=False).encode("utf-8"), "application/json; charset=utf-8")

        def do_GET(self):
            parsed = urllib.parse.urlparse(self.path)
            path = parsed.path
            if path in ("/", "/index.html"):
                self._send(200, index_html.encode("utf-8"), "text/html; charset=utf-8")
            elif path == "/api/status":
                with lock:
                    payload = dict(state)
                self._send_json(200, payload)
            elif path.startswith("/out/"):
                fname = Path(path[5:]).name
                fp = default_out / fname
                if fp.exists() and fp.is_file():
                    ct = "text/html; charset=utf-8" if fp.suffix == ".html" else "text/plain; charset=utf-8"
                    self._send(200, fp.read_bytes(), ct)
                else:
                    self._send(404, b"<html><body style='font-family:sans-serif;padding:24px'>Raportit pole veel genereeritud. Vajuta vasakult anal&uuml;&uuml;si nuppu.</body></html>", "text/html; charset=utf-8")
            else:
                self._send(404, b"Not found", "text/plain")

        def do_POST(self):
            parsed = urllib.parse.urlparse(self.path)
            path = parsed.path
            try:
                length = int(self.headers.get("Content-Length", "0"))
            except ValueError:
                self._send_json(400, {"ok": False, "error": "Invalid Content-Length"})
                return

            if path == "/api/upload":
                qs = urllib.parse.parse_qs(parsed.query)
                raw_name = (qs.get("filename") or [self.headers.get("X-Filename") or "uploaded_dna.vcf"])[0]
                safe_name = Path(raw_name).name or "uploaded_dna.vcf"
                safe_name = "".join(c if (c.isalnum() or c in "._-") else "_" for c in safe_name)
                if length <= 0:
                    self._send_json(400, {"ok": False, "error": "Empty upload body"})
                    return
                dst = upload_dir / safe_name
                rem = length
                total_written = 0
                try:
                    with dst.open("wb") as fh:
                        while rem > 0:
                            chunk = self.rfile.read(min(rem, 1024 * 1024))
                            if not chunk:
                                break
                            fh.write(chunk)
                            rem -= len(chunk)
                            total_written += len(chunk)
                except Exception as exc:
                    self._send_json(500, {"ok": False, "error": str(exc)})
                    return
                self._send_json(200, {"ok": True, "path": str(dst), "filename": safe_name, "size": total_written})
                return

            try:
                raw_body = self.rfile.read(length).decode("utf-8") if length > 0 else "{}"
                data = json.loads(raw_body)
                if not isinstance(data, dict):
                    raise ValueError("JSON body must be an object")
            except Exception as exc:
                self._send_json(400, {"ok": False, "error": f"Invalid JSON: {exc}"})
                return

            if path == "/api/browse":
                mode = "dir" if data.get("mode") == "dir" else "file"
                title = str(data.get("title") or ("Select directory" if mode == "dir" else "Select file"))
                ok, res_s = _run_tk_dialog(mode=mode, title=title)
                if ok:
                    self._send_json(200, {"ok": True, "path": res_s})
                else:
                    self._send_json(503, {"ok": False, "error": res_s})
                return

            if path != "/api/run":
                self._send_json(404, {"ok": False, "error": "Not found"})
                return

            with lock:
                if state["running"]:
                    self._send_json(409, {"ok": False, "error": "Eelmine töö veel käib"})
                    return

            act = data.get("action", "all")
            vcf = data.get("vcf") or (str(default_vcf) if default_vcf else "")
            sample_arg = (data.get("sample") or "").strip()
            imp = (data.get("imp") or "").strip()
            bld = data.get("build") or "auto"
            lang_arg = data.get("lang") or default_lang
            base = ["--vcf", vcf, "--build", bld, "--lang", lang_arg, "--out-dir", str(default_out)]
            if sample_arg:
                base += ["--sample", sample_arg]
            if imp:
                base += ["--imputed-dir", imp]
            else:
                base += ["--no-imputed"]

            if act == "all":
                cmd = [*base, "all", "--offline"]
                if data.get("pgs_ids"):
                    cmd += ["--ids", data["pgs_ids"]]
            elif act == "qc":
                cmd = [*base, "qc"]
            elif act == "panels":
                cmd = [*base, "panels"]
                flt = (data.get("filter") or "").strip()
                if flt:
                    cmd += ["--gene", flt]
            elif act == "pgs":
                cmd = [*base, "pgs"]
                if data.get("pgs_ids"):
                    cmd += ["--ids", data["pgs_ids"]]
                else:
                    cmd += ["--offline"]
            elif act == "pgx":
                cmd = [*base, "pgx"]
            elif act == "clinvar":
                cmd = [*base, "clinvar"]
            elif act == "update_cv":
                cmd = [*base, "clinvar", "--update-clinvar"]
            elif act == "ancestry":
                cmd = [*base, "ancestry"]
            elif act == "export_23":
                cmd = [*base, "export", "--format", "23andme"]
            elif act == "compare":
                vcf2 = (data.get("vcf2") or "").strip()
                if not vcf2:
                    self._send_json(400, {"ok": False, "error": "Sisesta 2. genoomi failitee"})
                    return
                cmd = ["compare", "--vcf1", vcf, "--vcf2", vcf2, "--build", bld, "--lang", lang_arg, "--out-dir", str(default_out)]
                if sample_arg:
                    cmd += ["--sample1", sample_arg]
                if data.get("cmp_pgs"):
                    cmd += ["--pgs"]
            else:
                self._send_json(400, {"ok": False, "error": "Tundmatu tegevus"})
                return

            threading.Thread(target=run_job, args=(cmd,), daemon=True).start()
            self._send_json(200, {"ok": True})

    srv = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    url = f"http://127.0.0.1:{port}/"
    print(f"=== Kohalik Genoomi-uurija v{__version__} veebiliides: {url} ===")
    print("  Sulgemiseks vajuta terminalis Ctrl+C.")
    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        print("\nVeebiliides suletud.")
    finally:
        srv.server_close()
        shutil.rmtree(upload_dir, ignore_errors=True)
