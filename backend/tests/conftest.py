"""Pytest process-wide compatibility settings for Windows test clients."""

import asyncio
import sys


# Starlette/FastAPI's synchronous TestClient uses an anyio portal.  The
# default Windows Proactor loop can deadlock while that portal starts; the
# selector loop is sufficient for these HTTP endpoint tests and avoids it.
if sys.platform == "win32":
    asyncio.set_event_loop_policy(asyncio.WindowsSelectorEventLoopPolicy())
