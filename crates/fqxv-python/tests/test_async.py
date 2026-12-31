"""The async client pattern that `fqxv.remote` documents: the IO-free primitives with an
`httpx.AsyncClient`, fetching row groups concurrently."""

import asyncio
import pathlib
import threading

import fqxv
import pytest
from test_remote import _RangeServer

httpx = pytest.importorskip("httpx")

FIXTURES = pathlib.Path(__file__).resolve().parents[2] / "fqxv" / "tests" / "fixtures"
ARCHIVE = FIXTURES / "multiblock.fqxv"


async def _names(url, total_size):
    async with httpx.AsyncClient(trust_env=False) as client:

        async def get(byte_range):
            headers = {"Range": f"bytes={byte_range}"}
            response = await client.get(url, headers=headers)
            response.raise_for_status()
            return response.content

        index, need = fqxv.parse_index_suffix(await get("-65536"), total_size)
        assert need is None
        assert index is not None

        async def group_names(group):
            start, end = index.stream_range(group, "names")
            coded = await get(f"{start}-{end - 1}")
            index.verify_stream(group, "names", coded)
            return fqxv.decode_names_bytes(coded)

        groups = await asyncio.gather(*map(group_names, range(index.num_groups)))
        return [name for names in groups for name in names]


def test_concurrent_range_fetches_match_a_local_decode():
    httpd = _RangeServer(str(FIXTURES))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    try:
        host, port = httpd.server_address[:2]
        url = f"http://{host}:{port}/{ARCHIVE.name}"
        names = asyncio.run(_names(url, ARCHIVE.stat().st_size))
    finally:
        httpd.shutdown()
    assert names == [r.name for r in fqxv.open(ARCHIVE)]
