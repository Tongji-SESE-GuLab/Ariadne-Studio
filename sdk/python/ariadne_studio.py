"""Official synchronous client for studio.api/1. Python 3.9+, standard library only."""
from __future__ import annotations

import http.client
import itertools
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile
import threading
import time
from urllib.parse import urlsplit


class StudioError(RuntimeError):
    """The server rejected the request. See the message for the failed operation."""


class Studio:
    """Use as a context manager. Omit url to own a private Studio process.

    With url set to the full launch URL, the client shares the active desktop
    document. Closing that client leaves the desktop and its jobs running.
    """

    def __init__(self, *paths, url=None, binary=None, timeout=1800, env=None):
        self._proc = self._address = self._files = None
        self._lock = threading.RLock()
        self._ids = itertools.count(1)
        self._timeout = timeout
        self._closed = False
        if url:
            if paths:
                raise ValueError("Use load() to open another document")
            u = urlsplit(url.strip())
            if (u.scheme != "http" or u.hostname not in ("127.0.0.1", "localhost", "::1")
                    or not u.fragment or u.username or u.query or u.path not in ("", "/")):
                raise ValueError("Expected a complete localhost Studio launch URL")
            self._address = (u.hostname, u.port)
            self._key = u.fragment
        else:
            self._files = tempfile.TemporaryDirectory(prefix="studio-io-")
            exe = binary or os.environ.get("ARIADNE_STUDIO_BIN", "ariadne-studio")
            try:
                self._proc = subprocess.Popen(
                    [exe, "stdio", "--workspace", self._files.name, "--", *paths],
                    stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                    env=({**os.environ, **env} if env else None))
            except Exception:
                self._files.cleanup()
                raise

    def _post(self, method, p, raw=False):
        if not method.isascii() or not method.replace("-", "").isalnum():
            raise ValueError("Invalid operation name")
        conn = http.client.HTTPConnection(*self._address, timeout=self._timeout)
        data = isinstance(p, bytes)
        payload = p if data else json.dumps(p, allow_nan=False).encode("utf-8")
        try:
            conn.request("POST", "/api/v1/" + method, payload, headers={
                "X-Studio-Key": self._key,
                "Content-Type": "application/octet-stream" if data else "application/json"})
            res = conn.getresponse()
            body = res.read()
            if raw and res.status == 200:
                return body
            return json.loads(body)
        finally:
            conn.close()

    def _stdio(self, method, p):
        tag = next(self._ids)
        q = {"id": tag, "method": method, "params": p}
        self._proc.stdin.write(json.dumps(q, ensure_ascii=False, allow_nan=False).encode("utf-8") + b"\n")
        self._proc.stdin.flush()
        line = self._proc.stdout.readline()
        if not line:
            raise StudioError("Studio process closed the connection")
        out = json.loads(line)
        if out.get("id") != tag:
            raise StudioError("Response id mismatch")
        return out

    def request(self, method, params=None):
        """Return the whole response, including state, preview and dry_run if supplied."""
        with self._lock:
            if self._closed:
                raise StudioError("Client is closed")
            params = {} if params is None else params
            reply = self._post(method, params) if self._address else self._stdio(method, params)
            if not reply.get("ok"):
                raise StudioError(reply.get("error", "Invalid response"))
            return reply

    def call(self, method, **params):
        return self.request(method, params)["result"]

    def guard(self):
        """Capture a precondition to pass as **guard when applying a later edit."""
        s = self.call("summary")
        return {k: s[k] for k in ("project", "revision")}

    def command(self, line, **guard):
        """File and engine commands return client events. Use run(), load() or export() to execute."""
        response = self.call("command", line=line, **guard)
        if response.get("kind") == "wait":
            event = response["payload"]
            if "ms" in event:
                time.sleep(event["ms"] / 1000)
            if "id" in event:
                self.wait(event["id"])
        return response

    def query(self, line, **guard):
        return self.call("query", line=line, **guard)["payload"]

    def refinement_history(self, **guard):
        """Accepted refinements, their parent versions and the available snapshots."""
        return self.call("refinement-history", **guard)

    def refinement_residuals(self, **options):
        """Return a fit page, or the submitted observations for index=1, 2, ..."""
        return self.call("refinement-residuals", **options)

    def refinement_summary(self, *, calculate=False, **guard):
        """Read fitted or freshly evaluated statistics. residual is [minimum, maximum]."""
        return self.call("refinement-summary", calculate=calculate, **guard)

    def update_parameters(self, path, *, apply=False, xyz_only=False, block=None, **guard):
        """Preview matching sites or commit one undoable change. Returns the change report."""
        response = self.load(path, mode="update" if apply else "update-preview",
                             block=block, options=["-xyz"] if xyz_only else [], **guard)
        return response["result"]["payload"] if apply else response["result"]

    def script(self, source, *args, dry_run=True, label="Python", **guard):
        """Review a multiline file. Pass dry_run=False to commit all steps in one edit."""
        return self.request("script", dict(source=source, args=list(args), dry_run=dry_run, label=label, **guard))

    def batch(self, lines, *, dry_run=False, label="Python", **guard):
        return self.request("batch", dict(lines=list(lines), dry_run=dry_run, label=label, **guard))

    def run(self, action, *, engine="default", wait=True, options=None, on_progress=None, **guard):
        """Pass on_progress(point) for live updates, or wait=False and use wait() later."""
        if on_progress is not None and not wait:
            raise ValueError("Pass on_progress to wait() when using wait=False")
        job = self._check(self.call("run", action=action, engine=engine, options=options or {},
                                    wait=wait and on_progress is None, **guard))
        return self.wait(job["id"], on_progress=on_progress) if on_progress is not None else job

    @staticmethod
    def _check(job):
        if job["status"] in ("failed", "cancelled"):
            raise StudioError(job.get("error") or job["status"])
        return job

    def progress(self, job_id):
        """Return status and the latest provisional fitted points while running."""
        return self.call("job-progress", id=job_id)

    def wait(self, job_id, *, timeout=None, interval=0.25, on_progress=None):
        """Deliver new provisional points once. The final model carries the full trace."""
        deadline = time.monotonic() + (self._timeout if timeout is None else timeout)
        seen = set()
        while True:
            j = self._check(self.progress(job_id))
            if j["status"] == "succeeded":
                return self._check(self.call("job", id=job_id))
            if on_progress is not None:
                for point in j.get("progress", {}).get("recent", []):
                    key = (point["cycle"], point["stage"], point["step"])
                    if key not in seen:
                        seen.add(key)
                        on_progress(point)
            if time.monotonic() >= deadline:
                raise TimeoutError(job_id)
            time.sleep(interval)

    def load(self, *paths, mode="open", block=None, **guard):
        """Submit explicit files, including binary MTZ, CCP4, and .ariadne archives."""
        paths = [Path(p) for p in paths]
        if not paths or len({p.name for p in paths}) != len(paths):
            raise ValueError("Supply one or more uniquely named files")
        params = {"mode": mode, **guard}
        if block is not None:
            params["block"] = block
        with self._lock:
            if self._address:
                chunks = [p.read_bytes() for p in paths]
                params["files"] = [{"name": p.name, "size": len(b)} for p, b in zip(paths, chunks)]
                header = json.dumps(params, ensure_ascii=False).encode("utf-8")
                return self.request("upload", b"".join([struct.pack("<I", len(header)), header, *chunks]))
            with tempfile.TemporaryDirectory(dir=self._files.name) as tmp:
                d = Path(tmp)
                for p in paths:
                    shutil.copyfile(p, d / p.name)
                return self.request("read", dict(paths=[str(Path(d.name) / p.name) for p in paths], **params))

    def download(self, format, **params):
        """Return bytes for any format including job artifacts and binary map data."""
        with self._lock:
            if self._closed:
                raise StudioError("Client is closed")
            params = dict(format=format, **params)
            if self._address:
                raw = self._post("download", params, True)
                if not isinstance(raw, bytes):
                    raise StudioError(raw.get("error", "Download failed"))
                return raw
            with tempfile.TemporaryDirectory(dir=self._files.name) as tmp:
                d = Path(tmp)
                self.call("write", path=str(Path(d.name) / "result"), **params)
                return (d / "result").read_bytes()

    def export(self, path, format=None, **params):
        """Write to a fresh file. The source is never overwritten."""
        path = Path(path)
        suffix = path.suffix[1:].lower()
        data = self.download(format or ("bundle" if suffix == "zip" else suffix), **params)
        with path.open("xb") as f:
            f.write(data)
        return path

    def close(self):
        with self._lock:
            if self._closed:
                return
            self._closed = True
            if self._proc is not None:
                try:
                    self._proc.stdin.close()
                    self._proc.wait(timeout=15)
                except subprocess.TimeoutExpired:
                    self._proc.terminate()
                    self._proc.wait()
                finally:
                    self._proc.stdout.close()
                    self._files.cleanup()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
