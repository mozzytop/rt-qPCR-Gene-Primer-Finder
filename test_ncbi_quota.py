"""Acceptance checks for the shared NCBI quota (fake clock, mocked Entrez)."""

import traceback
import unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
from unittest.mock import patch

from Bio import Entrez

import ncbi_fixtures as fx
import ncbi_queries
from ncbi_queries import (
    APP_TOOL_NAME,
    EntrezClient,
    NCBIRateLimitError,
    NCBIRateLimiter,
    SlidingWindowRateLimiter,
    search_pmc_for_primer_pairs,
    user_facing_error,
)

SECRET_KEY = "super-secret-key-123"
SECRET_EMAIL = "private.person@example.test"


class RecordingLimiter(NCBIRateLimiter):
    """Records every slot granted, per API key."""

    def __init__(self, clock):
        super().__init__(clock=clock, sleep=clock.sleep)
        self.slots: list[tuple[str | None, float]] = []

    def acquire(self, api_key):
        slot = super().acquire(api_key)
        self.slots.append((api_key, slot))
        return slot

    def times(self, api_key=None):
        return [t for key, t in self.slots if key == api_key]


def make_client(clock, **kwargs):
    limiter = RecordingLimiter(clock)
    kwargs.setdefault("retry_backoff", 0.5)
    return EntrezClient(limiter, sleep=clock.sleep, **kwargs), limiter


class SlidingWindowTest(unittest.TestCase):
    def test_never_more_than_limit_in_any_second(self):
        clock = fx.FakeClock()
        limiter = SlidingWindowRateLimiter(3, 1.0, clock=clock, sleep=clock.sleep)
        slots = [limiter.acquire() for _ in range(10)]
        self.assertEqual(fx.max_in_any_window(slots), 3)
        # 10 requests at 3/s need at least 3 seconds.
        self.assertGreaterEqual(slots[-1] - slots[0], 3.0)

    def test_idle_time_restores_capacity(self):
        clock = fx.FakeClock()
        limiter = SlidingWindowRateLimiter(3, 1.0, clock=clock, sleep=clock.sleep)
        for _ in range(3):
            limiter.acquire()
        clock.advance(5)
        before = clock()
        limiter.acquire()
        self.assertEqual(clock(), before)  # no wait


class SharedLimitTest(unittest.TestCase):
    def run_sessions(self, client, sessions, requests_each):
        fake = fx.FakeNCBI(pmc_search=lambda term: ["1"])
        start = Barrier(len(sessions), timeout=5)

        def session(creds):
            start.wait()
            for _ in range(requests_each):
                client.esearch(creds, db="pmc", term="x")

        with patch.object(Entrez, "_open", fake), ThreadPoolExecutor(len(sessions)) as pool:
            for future in [pool.submit(session, c) for c in sessions]:
                future.result(timeout=10)
        return fake

    def test_simultaneous_unkeyed_sessions_share_three_per_second(self):
        clock = fx.FakeClock()
        client, limiter = make_client(clock)
        sessions = [{"email": f"user{i}@example.test", "api_key": None} for i in range(4)]
        fake = self.run_sessions(client, sessions, requests_each=5)

        times = limiter.times(None)
        self.assertEqual(len(times), 20)
        self.assertEqual(fx.max_in_any_window(times), 3)
        self.assertEqual(len(fake.requests), 20)

    def test_sessions_sharing_a_key_share_ten_per_second(self):
        clock = fx.FakeClock()
        client, limiter = make_client(clock)
        sessions = [{"email": f"user{i}@example.test", "api_key": "shared-key"} for i in range(3)]
        self.run_sessions(client, sessions, requests_each=12)

        times = limiter.times("shared-key")
        self.assertEqual(len(times), 36)
        self.assertEqual(fx.max_in_any_window(times), 10)

    def test_each_key_and_the_unkeyed_pool_are_limited_separately(self):
        clock = fx.FakeClock()
        client, limiter = make_client(clock)
        sessions = [
            {"email": "a@example.test", "api_key": "key-a"},
            {"email": "b@example.test", "api_key": "key-b"},
            {"email": "c@example.test", "api_key": None},
        ]
        self.run_sessions(client, sessions, requests_each=12)
        self.assertLessEqual(fx.max_in_any_window(limiter.times("key-a")), 10)
        self.assertLessEqual(fx.max_in_any_window(limiter.times("key-b")), 10)
        self.assertLessEqual(fx.max_in_any_window(limiter.times(None)), 3)

    def test_buckets_do_not_borrow_from_each_other(self):
        clock = fx.FakeClock()
        limiter = NCBIRateLimiter(clock=clock, sleep=clock.sleep)
        for key, burst in (("key-a", 10), ("key-b", 10), (None, 3)):
            for _ in range(burst):
                limiter.acquire(key)
        self.assertEqual(clock.sleeps, [])  # full bursts in every bucket, no waiting
        limiter.acquire(None)
        self.assertEqual(clock.sleeps, [1.0])  # the 4th unkeyed request waits

    def test_every_request_sends_tool_and_callers_email(self):
        clock = fx.FakeClock()
        client, _ = make_client(clock)
        fake = self.run_sessions(
            client,
            [{"email": "one@example.test", "api_key": None},
             {"email": "two@example.test", "api_key": "key-two"}],
            requests_each=2,
        )
        for request in fake.requests:
            self.assertEqual(request.params["tool"], APP_TOOL_NAME)
        by_email = {r.params["email"]: r.params.get("api_key") for r in fake.requests}
        self.assertEqual(by_email, {"one@example.test": None, "two@example.test": "key-two"})

    def test_default_client_is_shared_and_rate_limited(self):
        self.assertIs(ncbi_queries.NCBI_CLIENT.limiter, ncbi_queries.NCBI_RATE_LIMITER)
        self.assertEqual(ncbi_queries.NCBI_RATE_LIMITER.limiter_for(None).max_requests, 3)
        self.assertEqual(ncbi_queries.NCBI_RATE_LIMITER.limiter_for("k").max_requests, 10)
        self.assertEqual(Entrez.max_tries, 1)  # Biopython must not retry behind our back


class RetryTest(unittest.TestCase):
    def test_retries_consume_quota(self):
        clock = fx.FakeClock()
        client, limiter = make_client(clock, max_attempts=4)
        attempts = []

        def throttle_twice(request):
            attempts.append(request)
            if len(attempts) <= 2:
                raise fx.http_error(429)

        fake = fx.FakeNCBI(pmc_search=lambda term: ["1"], before_response=throttle_twice)
        with patch.object(Entrez, "_open", fake):
            result = client.esearch({"email": "a@example.test", "api_key": None}, db="pmc", term="x")

        self.assertEqual(list(result["IdList"]), ["1"])
        self.assertEqual(len(attempts), 3)
        self.assertEqual(len(limiter.times(None)), 3)  # one slot per attempt

    def test_retries_from_other_sessions_share_the_same_window(self):
        clock = fx.FakeClock()
        client, limiter = make_client(clock, max_attempts=3, retry_backoff=0)
        calls = []

        def fail_first_attempt_per_session(request):
            calls.append(request.params["email"])
            if calls.count(request.params["email"]) == 1:
                raise fx.http_error(503)

        fake = fx.FakeNCBI(pmc_search=lambda t: ["1"], before_response=fail_first_attempt_per_session)
        with patch.object(Entrez, "_open", fake), ThreadPoolExecutor(3) as pool:
            futures = [
                pool.submit(client.esearch, {"email": f"s{i}@example.test", "api_key": None},
                            db="pmc", term="x")
                for i in range(3)
            ]
            for f in futures:
                f.result(timeout=10)

        times = limiter.times(None)
        self.assertEqual(len(times), 6)  # 3 failures + 3 retries
        self.assertEqual(fx.max_in_any_window(times), 3)

    def test_persistent_429_gives_retry_message_without_credentials(self):
        clock = fx.FakeClock()
        client, limiter = make_client(clock, max_attempts=3)

        def always_throttle(request):
            raise fx.http_error(
                429,
                url=f"https://eutils.ncbi.nlm.nih.gov/x?email={SECRET_EMAIL}&api_key={SECRET_KEY}",
            )

        fake = fx.FakeNCBI(before_response=always_throttle)
        with patch.object(Entrez, "_open", fake):
            with self.assertRaises(NCBIRateLimitError) as caught:
                client.efetch_text(
                    {"email": SECRET_EMAIL, "api_key": SECRET_KEY}, db="pmc", id="1"
                )

        exc = caught.exception
        message = user_facing_error(exc, SECRET_EMAIL, SECRET_KEY)
        self.assertIn("try again", message.lower())
        self.assertIn("429", message)
        rendered = "".join(traceback.format_exception(exc))
        for secret in (SECRET_KEY, SECRET_EMAIL):
            self.assertNotIn(secret, message)
            self.assertNotIn(secret, rendered)
        self.assertEqual(len(limiter.times(SECRET_KEY)), 3)

    def test_non_retryable_errors_are_not_retried(self):
        clock = fx.FakeClock()
        client, limiter = make_client(clock)
        fake = fx.FakeNCBI(before_response=lambda r: (_ for _ in ()).throw(fx.http_error(400)))
        with patch.object(Entrez, "_open", fake):
            with self.assertRaises(ncbi_queries.NCBIRequestError) as caught:
                client.esearch({"email": "a@example.test", "api_key": SECRET_KEY}, db="pmc", term="x")
        self.assertEqual(len(limiter.times(SECRET_KEY)), 1)
        self.assertNotIn(SECRET_KEY, str(caught.exception))


class PMCBudgetTest(unittest.TestCase):
    def setUp(self):
        self.clock = fx.FakeClock()
        self.client, self.limiter = make_client(self.clock)
        patcher = patch.object(ncbi_queries, "NCBI_CLIENT", self.client)
        patcher.start()
        self.addCleanup(patcher.stop)

    def search(self, fake, budget=20, api_key=None):
        with patch.object(Entrez, "_open", fake):
            return search_pmc_for_primer_pairs(
                "FIXG1", "Homo sapiens", fx.FIXTURE_CDS, budget=budget,
                email="a@example.test", api_key=api_key,
            )

    @staticmethod
    def pmc_fetches(fake):
        return [r.params["id"] for r in fake.requests if r.utility == "efetch" and r.db == "pmc"]

    def test_fallback_shares_one_budget_and_deduplicates(self):
        def pmc_search(term):
            if "primer" in term and "open access" in term:
                return [str(i) for i in range(1, 9)] + ["3", "5"]  # 8 unique, duplicates
            if "open access" in term:
                return [str(i) for i in range(1, 60)]  # overlaps the focused hits
            return []

        fake = fx.FakeNCBI(pmc_search=pmc_search)
        result = self.search(fake)

        fetched = self.pmc_fetches(fake)
        self.assertEqual(len(fetched), 20)
        self.assertEqual(len(set(fetched)), 20)  # deduplicated before fetching
        self.assertEqual(fetched[:8], [str(i) for i in range(1, 9)])
        self.assertEqual(result.articles_fetched, 20)
        self.assertTrue(result.budget_exhausted)
        self.assertIn("broad", result.stages_run)
        self.assertFalse(result.partial)

    def test_budget_is_configurable(self):
        fake = fx.FakeNCBI(pmc_search=lambda term: [str(i) for i in range(1, 50)])
        result = self.search(fake, budget=5)
        self.assertEqual(len(self.pmc_fetches(fake)), 5)
        self.assertEqual(result.budget, 5)
        with patch.dict("os.environ", {"PMC_ARTICLE_BUDGET": "7"}):
            self.assertEqual(ncbi_queries.configured_pmc_article_budget(), 7)
        with patch.dict("os.environ", {"PMC_ARTICLE_BUDGET": "nonsense"}):
            self.assertEqual(ncbi_queries.configured_pmc_article_budget(), 20)

    def test_fallback_skipped_when_focused_search_finds_a_pair(self):
        body = (
            f"qPCR used the forward 5'-{fx.FORWARD_PRIMER}-3' and the "
            f"reverse 5'-{fx.REVERSE_PRIMER}-3' oligonucleotides."
        )
        fake = fx.FakeNCBI(
            pmc_search=lambda term: ["11", "12"] if "primer" in term else ["99"],
            pmc_articles={"11": fx.pmc_article_xml("11", body)},
        )
        result = self.search(fake)
        self.assertTrue(result.verified_pairs)
        self.assertNotIn("broad", result.stages_run)
        self.assertNotIn("99", self.pmc_fetches(fake))

    def test_pmc_requests_go_through_the_shared_limiter(self):
        fake = fx.FakeNCBI(pmc_search=lambda term: [str(i) for i in range(1, 50)])
        self.search(fake)
        times = self.limiter.times(None)
        self.assertEqual(len(times), len(fake.requests))
        self.assertEqual(fx.max_in_any_window(times), 3)

    def test_simulated_429_returns_partial_results_with_retry_message(self):
        def throttle_after_three_articles(request):
            if request.utility == "efetch" and len(
                [r for r in fake.requests if r.utility == "efetch"]
            ) > 3:
                raise fx.http_error(
                    429, url=f"https://eutils.ncbi.nlm.nih.gov/x?api_key={SECRET_KEY}"
                )

        fake = fx.FakeNCBI(
            pmc_search=lambda term: [str(i) for i in range(1, 50)],
            before_response=throttle_after_three_articles,
        )
        result = self.search(fake, api_key=SECRET_KEY)

        self.assertTrue(result.partial)
        self.assertTrue(result.throttled)
        self.assertEqual(result.articles_fetched, 3)
        self.assertIn("partial", result.notice)
        self.assertIn("try search pmc for primers again", result.notice.lower())
        self.assertNotIn(SECRET_KEY, result.notice)

    def test_429_before_any_article_still_reports_retry(self):
        fake = fx.FakeNCBI(before_response=lambda r: (_ for _ in ()).throw(fx.http_error(429)))
        result = self.search(fake)
        self.assertTrue(result.throttled)
        self.assertEqual(result.articles, [])
        self.assertIn("again", result.notice)


if __name__ == "__main__":
    unittest.main()
