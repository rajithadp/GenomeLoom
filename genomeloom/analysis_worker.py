"""Run a new, prepared GenomeLoom analysis job from a detached local worker."""
import argparse
from genomeloom.analysis_job import enabled, run_job


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_folder")
    args=parser.parse_args()
    if not enabled():
        parser.error("Local GenomeLoom analysis worker is not enabled.")
    result=run_job(args.run_folder)
    print(result["status"],result.get("message",""),flush=True)


if __name__=="__main__":
    main()
