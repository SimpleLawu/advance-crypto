#!/usr/bin/env python3
import json
import subprocess
import sys
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse


ROOT = Path(__file__).resolve().parent
EXECUTABLE = ROOT / "rs_repair_tool"
SOURCE = ROOT / "rs_repair_tool.cpp"


def ensure_backend_binary():
    if EXECUTABLE.exists() and EXECUTABLE.stat().st_mtime >= SOURCE.stat().st_mtime:
        return
    subprocess.run(
        ["g++", "-std=c++17", str(SOURCE), "-O2", "-o", str(EXECUTABLE)],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )


class RepairHandler(SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=str(ROOT), **kwargs)

    def do_GET(self):
        parsed = urlparse(self.path)
        if parsed.path == "/api/repair":
            self.handle_repair(parsed.query)
            return
        if parsed.path == "/":
            self.path = "/index.html"
        super().do_GET()

    def handle_repair(self, query):
        params = parse_qs(query)
        message = params.get("message", ["3,5,6,1"])[0]
        erase = params.get("erase", ["5"])[0]

        try:
            ensure_backend_binary()
            result = subprocess.run(
                [str(EXECUTABLE), "--json", "--message", message, "--erase", erase],
                cwd=ROOT,
                check=True,
                capture_output=True,
                text=True,
            )
            payload = json.loads(result.stdout)
            self.send_json(200, payload)
        except subprocess.CalledProcessError as exc:
            message = (exc.stderr or exc.stdout or "backend command failed").strip()
            self.send_json(400, {"error": message})
        except Exception as exc:
            self.send_json(500, {"error": str(exc)})

    def send_json(self, status, payload):
        body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


def main():
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8000
    server = ThreadingHTTPServer(("127.0.0.1", port), RepairHandler)
    print(f"Serving frontend and API at http://127.0.0.1:{port}")
    print(f"Repair API: http://127.0.0.1:{port}/api/repair?message=3,5,6,1&erase=5")
    server.serve_forever()


if __name__ == "__main__":
    main()
