#!/usr/bin/env python3
"""Minimal CONNECT-only domain allowlist, for an isolated research container."""
import os
import select
import socket
import socketserver
import sys

ALLOWED = frozenset(os.environ.get("TCR_ALLOWED_HOSTS", "opencode.ai,models.dev").split(","))

class ProxyHandler(socketserver.StreamRequestHandler):
    def handle(self):
        upstream = None
        try:
            self.connection.settimeout(15)
            line = self.rfile.readline(8193)
            parts = line.decode("ascii", "replace").strip().split(" ")
            if len(parts) != 3:
                self.wfile.write(b"HTTP/1.1 400 Bad Request\r\n\r\n")
                return
            method, target, _ = parts
            # Discard request headers; a full HTTP proxy isn't needed.
            for _ in range(100):
                header = self.rfile.readline(8193)
                if header in (b"\r\n", b"\n", b""):
                    break
                if len(header) > 8192:
                    return
            else:
                return
            host, sep, port_s = target.rpartition(":")
            allowed = (method == "CONNECT" and sep and port_s == "443" and
                       host.lower() in ALLOWED and host == host.lower())
            print(f"proxy decision={'ALLOW' if allowed else 'DENY'} method={method} target={target}", flush=True)
            if not allowed:
                self.wfile.write(b"HTTP/1.1 403 Forbidden\r\nContent-Length: 0\r\n\r\n")
                self.wfile.flush()
                return
            try:
                upstream = socket.create_connection((host, 443), timeout=15)
            except OSError as exc:
                print(f"proxy upstream_error={exc!r} host={host}", flush=True)
                self.wfile.write(b"HTTP/1.1 502 Bad Gateway\r\nContent-Length: 0\r\n\r\n")
                self.wfile.flush()
                return
            self.wfile.write(b"HTTP/1.1 200 Connection Established\r\n\r\n")
            self.wfile.flush()
            self.connection.settimeout(None)
            upstream.settimeout(None)
            while True:
                readable, _, _ = select.select([self.connection, upstream], [], [], 300)
                if not readable:
                    break
                for src in readable:
                    data = src.recv(65536)
                    if not data:
                        return
                    dst = upstream if src is self.connection else self.connection
                    dst.sendall(data)
        except (OSError, ValueError) as exc:
            print(f"proxy connection_error={exc!r}", flush=True)
        finally:
            if upstream is not None:
                upstream.close()

class ProxyServer(socketserver.ThreadingTCPServer):
    allow_reuse_address = True
    daemon_threads = True

print(f"proxy listening 0.0.0.0:3128 allowed_hosts={sorted(ALLOWED)}", flush=True)
with ProxyServer(("0.0.0.0", 3128), ProxyHandler) as server:
    server.serve_forever()
