"""python -m tumorkit.serve http --home DIR [--port 8765] [--host 127.0.0.1] [--remote-only]
python -m tumorkit.serve mcp --home DIR

``DIR`` is a store folder; without ``--home`` the ``TUMORKIT_HOME`` environment variable is
read, as the app does. A folder that does not exist is refused, not made. ``TUMORKIT_TOKEN``,
when set, is the bearer token every HTTP request must carry. ``--remote-only`` (or
``TUMORKIT_SERVE_REMOTE=1``) treats every caller as remote and needs the token: for a server
behind a proxy, whose callers all arrive from this machine.
"""

from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

from tumorkit.store import Store


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m tumorkit.serve",
                                     description="The kit's read-only tools over HTTP or MCP.")
    sub = parser.add_subparsers(dest="door", required=True)
    web = sub.add_parser("http", help="a read-only JSON API")
    mcp = sub.add_parser("mcp", help="a Model Context Protocol server over stdio")
    for p in (web, mcp):
        p.add_argument("--home", help="the store folder (default: $TUMORKIT_HOME)")
    web.add_argument("--port", type=int, default=8765)
    web.add_argument("--host", default="127.0.0.1")
    web.add_argument("--remote-only", action="store_true",
                     help="treat every caller as remote and require the token (behind a proxy; "
                          "also TUMORKIT_SERVE_REMOTE=1)")
    args = parser.parse_args(argv)

    home = args.home or os.environ.get("TUMORKIT_HOME")
    if not home:
        print("refused: give --home DIR or set TUMORKIT_HOME", file=sys.stderr)
        return 2
    if not Path(home).is_dir():
        print("refused: the store folder does not exist", file=sys.stderr)
        return 2
    store = Store(home)

    if args.door == "mcp":
        from tumorkit.serve import mcp as door

        out = sys.stdout.buffer
        sys.stdout = sys.stderr  # anything printed by mistake stays off the protocol stream
        door.serve_stdio(store, sys.stdin.buffer, out)
        return 0

    from tumorkit.serve import http as door

    try:
        remote_only = args.remote_only or os.environ.get("TUMORKIT_SERVE_REMOTE") == "1"
        server = door.make_server(store, args.host, args.port, os.environ.get("TUMORKIT_TOKEN"),
                                  remote_only=remote_only)
    except (ValueError, OSError) as err:
        print(f"refused: {err}", file=sys.stderr)
        return 2
    host, port = server.server_address[:2]
    print(f"tumorkit HTTP API on http://{host}:{port} (read-only; Ctrl+C stops it)",
          file=sys.stderr, flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    sys.exit(main())
