import os
import sys
import unittest
from pathlib import Path

hs3_root_dir = os.environ.get("HS3TESTSUITE_ROOT")
if hs3_root_dir:
    sys.path.insert(0, hs3_root_dir)

try:
    import hs3suite.runner
    from hs3suite.backends import _BACKENDS
    from hs3suite.runner import run_suite

    _BACKENDS["roofit"] = ("hs3testsuite_roofit_backend", "RooFitBackend")

    # The expectations of the FFT convolution fixtures encode the bin
    # misalignment that RooFFTConvPdf had before ROOT 6.44. The new values
    # match an exact quadrature of the convolution. Remove this override once
    # the suite is updated.
    _updated_scans = {
        "rf208_convolution_fft3": [641.8280685950522, 178.57137285845238, 0.0, 181.28075593618996, 794.2578591047095],
        "rf210_angularconv": [112.86889291992566, 26.25606982912268, 0.0, 31.50995091232153, 113.11172926797144],
    }
    _load_json = hs3suite.runner.load_json

    def _load_json_with_updated_scans(path):
        payload = _load_json(path)
        if Path(path).name == "expected.json" and payload.get("test_id") in _updated_scans:
            for check in payload["checks"]:
                if check["kind"] == "twice_delta_nll_scan":
                    check["expected"] = _updated_scans[payload["test_id"]]
        return payload

    hs3suite.runner.load_json = _load_json_with_updated_scans

except ImportError as e:
    TestHS3Suite = type(
        "TestHS3Suite",
        (unittest.TestCase,),
        dict(test_dependencies=lambda self, e=e: self.fail(f"Missing dependency: {e}")),
    )
else:
    hs3_root_path = Path(hs3_root_dir)
    try:
        results = run_suite(hs3_root_path, "roofit")
    except Exception as e:

        def test(self, e=e):
            self.fail(f"HS3TestSuite failed to run: {e}")

        test.__name__ = "test_hs3testsuite_execution"
        TestHS3Suite = type("TestHS3Suite", (unittest.TestCase,), {test.__name__: test})
    else:
        namespace = dict(__module__=__name__)
        for r in results:

            def _make(result):
                def test(self):
                    if result.status == "failed":
                        self.fail(result.message)
                    return

                test.__name__ = f"test_{result.test_id}__{result.check_id}"
                test.__doc__ = f"{result.test_id}::{result.check_id}"
                return test

            func = _make(r)
            namespace[func.__name__] = func
        TestHS3Suite = type("TestHS3Suite", (unittest.TestCase,), namespace)

if __name__ == "__main__":
    unittest.main()
