# /// script
# requires-python = ">=3.10"
# dependencies = ["wasmtime==51.0.0"]
# ///
"""Run with uv run test/gc-standalone.py from wasm/. No JS or WASI."""
from pathlib import Path
import sys
import wasmtime as wasm


def test(path):
    cfg = wasm.Config()
    cfg.wasm_function_references = True
    cfg.wasm_gc = True
    cfg.wasm_exceptions = True
    engine = wasm.Engine(cfg)
    module = wasm.Module.from_file(engine, path)
    assert not module.imports
    store = wasm.Store(engine)
    exports = wasm.Instance(store, module, []).exports(store)

    def call(name, *args):
        return exports[name](store, *args)

    def text(s):
        for i, c in enumerate(s):
            assert call("put_char", i, ord(c)) == 0
        return len(s)

    def solve(s, mode=0, method=0):
        return call("wasm_solve", text(s), mode, method, 17)

    def info(k):
        return call("info", k)

    def points():
        return [tuple(complex(call("path_coordinate", i, last, 2*j),
                              call("path_coordinate", i, last, 2*j+1))
                      for j in range(info(0)))
                for i in range(info(2)) for last in [int(call("root_field", i, 9))-1]]

    assert call("solve_text", text("z^3=1"), 1, 0, 17) == 3 and info(3) == 1
    assert solve("z^3=1", 2) == -22 and info(2) == 0
    for mode in (0, 1):
        assert solve("x^3=y; y^3=x", mode) == 9
        assert info(1) == 9 and info(3) == 1
        assert (info(7) > 0) == (mode == 0)
        roots = points()
        for x, y in roots:
            assert abs(x**3-y) < 1e-10 and abs(y**3-x) < 1e-10
        assert len({(round(x.real, 8), round(x.imag, 8)) for x, _ in roots}) == 9
        assert solve("x^3+y=1; y^3+z=1; z^3+x=1", mode) == 27 and info(3) == 1
        for x, y, z in points():
            assert max(abs(x**3+y-1), abs(y**3+z-1), abs(z**3+x-1)) < 1e-10
        assert solve("x^3+(1+i)*x=2i", mode) == 3 and info(3) == 1
        assert solve("y=3/2; y+z=2", mode) == 1
        assert [call("variable", j) for j in range(2)] == [2, 3]
        y, z = points()[0]
        assert abs(y-1.5) < 1e-12 and abs(z-0.5) < 1e-12

    for method in (0, 1, 2):
        assert solve("x^3=0", 1, method) == 1 and not info(3)
        assert call("root_field", 0, 2) == 2 and call("root_field", 0, 3) == 3
    assert solve("x^3=0") == 1 and not info(7) and not info(6)
    assert solve("x^3-3x+2") == 2 and not info(3)
    assert all(any(abs(x-r) < 1e-10 for (x,) in points()) for r in (-2, 1))
    assert solve("x*y=1; x*y=2") == 0 and not info(3)
    assert info(6) > 0 and info(9) > 0
    assert solve("x*(x-1e-8)=0", 1) == 2 and info(3) == 1
    assert solve("z**3 − 1.25e-4", 1) == 3 and info(3) == 1
    assert call("verify_text", text("x=2"), 1, 2., 0., 0., 0., 0., 0.) == 1
    assert call("variable", 0) == 3 and len(points()) == 3
    for s, status in [("x^1.5", -13), ("x*x^2147483647", -14), ("x/0", -18),
                      ("x/2=y", -21), ("x=1=2", -19), ("(x", -17),
                      ("(" * 33 + "x" + ")" * 33, -16), ("x+1e999", -12)]:
        assert solve(s) == status, s
        assert info(2) == 0 and not info(3)
    assert solve("x-1", 0, 3) == -22
    assert call("verify_text", text("x^3=1"), 1, 1., 0., 0., 0., 0., 0.) == 1
    assert call("verify_text", text("x^3=1"), 1, 2., 0., 0., 0., 0., 0.) == 0
    assert call("verify_text", text("x^3=0"), 1, 0., 0., 0., 0., 0., 0.) == 0

    # Fill the target slots directly. Each run takes one solver call.
    assert call("begin_segment", 1) == 4
    for k, c in [(0, -8.), (3, 1.)]:
        assert call("coefficient", k, 0., 0., c, 0.) == 0
    for mode in (0, 1):
        assert call("solve_system", mode, 0, -1) == 3 and info(3) == 1
        assert all(abs(z**3-8) < 1e-10 for (z,) in points())
    # One Wasm call processes every staged target. All paths use the
    # original base point. Reuse the same family for the next batch.
    def stage(*values):
        assert call("clear_values") == 0
        for v in values:
            assert call("put_value", float(v.real), float(v.imag)) == 0

    assert call("wasm_prepare", text("x^3=p"), 1 << 15, 0) == 1
    stage(1)
    assert call("wasm_set_start", 0, 0, 17) == 3
    stage(8, 0, 27, 1j)
    assert call("wasm_solve_many", 0) == 4
    for i, t in enumerate([8, 0, 27, 1j]):
        assert call("select_target", i) == (3 if t else 1)
        assert info(4) == 3 and bool(info(3)) == bool(t)
        assert all(abs(z**3-t) < 1e-10 for (z,) in points())
        assert all(0 <= call("path_outcome", i, j) < info(2) for j in range(3))
    stage(*range(1, 101))
    assert call("wasm_solve_many", 0) == 100
    for i in range(100):
        assert call("select_target", i) == 3 and info(3)
        assert all(abs(z**3-(i+1)) < 1e-10 for (z,) in points())
    assert call("wasm_prepare", text("x^2+y^2=1"), 0, 3) == 3
    stage(0, 1, 0, 1, 0, -1, 0)
    assert call("wasm_set_start", 2, 0, 17) == 2
    stage(0, 1, 0.6, 0, 0, 0, 1, 0, 0)
    assert call("wasm_solve_many", 0) == 3
    assert call("select_target", 0) == 2 and info(3)
    assert all(abs(abs(x)-0.8) < 1e-10 and abs(y-0.6) < 1e-10 for x,y in points())
    assert call("select_target", 1) == -29 and not info(2)
    assert call("select_target", 2) == 2 and info(3)
    assert all(abs(x) < 1e-10 and abs(abs(y)-1) < 1e-10 for x,y in points())
    higher = "x1^5=1+i;x2=x1;x3=x2;x4=x3"
    assert solve(higher, 1) == 5 and info(3)
    for x, y, z, w in points():
        assert abs(x**5 - (1+1j)) < 1e-10
        assert max(abs(y-x), abs(z-x), abs(w-x)) < 1e-10
    stage(*points()[0])
    assert call("verify_staged", text(higher)) == 1
    stage(0)
    assert call("wasm_deflate", text("x^4=0"), 4) == 4
    assert [call("deflation_rank", i) for i in range(4)] == [0, 0, 0, 1]
    assert call("wasm_prepare", text("x^2+y^2+z^2=1"), 0, 0) == 8
    assert call("wasm_witness", 0, 17) == 2 and info(3)
    assert call("witness_trace") < 1e-8
    print(path, "passed with zero imports")


if __name__ == "__main__":
    for filename in sys.argv[1:] or ["build/float64/systems.wasm", "build/adaptive/systems.wasm"]:
        test(Path(filename))
