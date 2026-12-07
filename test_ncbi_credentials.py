import io
import unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
from unittest.mock import patch
from urllib.parse import parse_qs, urlsplit

from Bio import Entrez

from ncbi_queries import fetch_pmc_fulltext


class NcbiCredentialsTest(unittest.TestCase):
    def test_concurrent_requests_keep_the_callers_credentials(self):
        requests_overlap = Barrier(2, timeout=5)

        def open_fixture(request):
            requests_overlap.wait()
            params = parse_qs(urlsplit(request.full_url).query)
            email = params["email"][0]
            api_key = params.get("api_key", [""])[0]
            return io.BytesIO(f"<p>{email}:{api_key}</p>".encode())

        with (
            patch.object(Entrez, "email", "process@example.test"),
            patch.object(Entrez, "api_key", "process-key"),
            patch.object(Entrez, "_open", side_effect=open_fixture),
            ThreadPoolExecutor(max_workers=2) as executor,
        ):
            keyed = executor.submit(
                fetch_pmc_fulltext, "PMC1", email="first@example.test", api_key="first-key"
            )
            unkeyed = executor.submit(
                fetch_pmc_fulltext, "PMC2", email="second@example.test", api_key=None
            )

            self.assertEqual(keyed.result(timeout=10).strip(), "first@example.test:first-key")
            self.assertEqual(unkeyed.result(timeout=10).strip(), "second@example.test:")
            self.assertEqual(Entrez.email, "process@example.test")
            self.assertEqual(Entrez.api_key, "process-key")


if __name__ == "__main__":
    unittest.main()
