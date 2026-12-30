"""Run the two original rank-two workers up to their last usable checkpoint."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LEAD = HERE / "lead"
sys.path.insert(0, str(LEAD))


def stop_after(save, last):
    def write(path, value):
        save(path, value)
        if path.name == last:
            print("Completed checkpoint", last)
            raise SystemExit(0)
    return write


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    target, = sys.argv[1:]
    sys.argv = ["", "g20", "first-g20", "rank2", "--direct-lobe", "8", "--compact", "6"]
    if target == "junctions":
        import magnetic
        assert magnetic.setup() == "g20"
        import supplement
        supplement.dump = stop_after(supplement.dump, "dumbbell.json")
        supplement.main()
    elif target == "perimeter4":
        # The original restart executes a specialized function in its own scope.
        # Change only its file writer, immediately before the call.
        script = LEAD / "resume20.py"
        src = script.read_text()
        call = "    scope['main']()"
        assert src.count(call) == 1
        src = src.replace(call, "    scope['dump'] = stop_after(scope['dump'], 'compact4.json')\n" + call)
        exec(compile(src, str(script), "exec"),
             {"__file__": str(script), "__name__": "__main__", "stop_after": stop_after})
    raise RuntimeError("Checkpoint was not reached")
