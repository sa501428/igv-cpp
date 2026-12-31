#!/usr/bin/env python3
import http.server
import os
import pathlib
import re
import subprocess
import sys
import threading


# Paths under /auth/ need this header, to test Resource::http_headers.
AUTH_HEADER = ("X-Igv-Test", "secret")
# Optional build-tree directory (generated BAM/VCF fixtures), served under /generated/.
GENERATED_ROOT = None


class RangeHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, _format, *args):
        pass

    def translate_path(self, path):
        if GENERATED_ROOT is not None and path.startswith("/generated/"):
            relative = path[len("/generated/"):].split("?", 1)[0]
            return str(GENERATED_ROOT / relative)
        return super().translate_path(path)

    def send_head(self):
        if self.path.startswith("/auth/"):
            if self.headers.get(AUTH_HEADER[0]) != AUTH_HEADER[1]:
                self.send_error(403, "Missing test header")
                return None
            self.path = self.path[len("/auth"):]
        path = self.translate_path(self.path)
        if os.path.isdir(path):
            return super().send_head()
        try:
            file = open(path, "rb")
        except OSError:
            self.send_error(404, "File not found")
            return None

        size = os.fstat(file.fileno()).st_size
        start, end = 0, size - 1
        match = re.match(r"bytes=(\d+)-(\d*)", self.headers.get("Range", ""))
        if match:
            start = int(match.group(1))
            if match.group(2):
                end = min(int(match.group(2)), end)
            if start > end:
                file.close()
                self.send_error(416, "Invalid range")
                return None
            self.send_response(206)
            self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
        else:
            self.send_response(200)
        self.send_header("Content-Type", "application/octet-stream")
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Content-Length", str(end - start + 1))
        self.end_headers()
        file.seek(start)
        self.range_remaining = end - start + 1
        return file

    def copyfile(self, source, outputfile):
        remaining = getattr(self, "range_remaining", None)
        if remaining is None:
            return super().copyfile(source, outputfile)
        while remaining:
            chunk = source.read(min(64 * 1024, remaining))
            if not chunk:
                break
            outputfile.write(chunk)
            remaining -= len(chunk)


def main():
    global GENERATED_ROOT
    executable = pathlib.Path(sys.argv[1]).resolve()
    root = pathlib.Path(sys.argv[2]).resolve()
    if len(sys.argv) > 3:
        GENERATED_ROOT = pathlib.Path(sys.argv[3]).resolve()
    handler = lambda *args, **kwargs: RangeHandler(*args, directory=root, **kwargs)
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        url = f"http://127.0.0.1:{server.server_port}"
        extra = ["with-generated"] if GENERATED_ROOT is not None else []
        return subprocess.run([str(executable), url, *extra], check=False).returncode
    finally:
        server.shutdown()
        thread.join()


if __name__ == "__main__":
    raise SystemExit(main())

