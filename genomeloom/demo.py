"""`genomeloom-demo [FOLDER] [ALIAS] [--somatic]`: write a small synthetic dataset."""
import runpy


def main() -> None:
    runpy.run_module("genomeloom.make_test_data", run_name="__main__")


if __name__ == "__main__":
    main()
