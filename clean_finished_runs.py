"""Removes the intermediate files (initial_alignments, iterative_search, denovo_search) from output directories of finished runs.
Directories of runs that stopped with an error or are still going are left as they are."""
import argparse
import os
import sys

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'py'))
import output_cleaner

def main(output_dirs, delete):
    total = 0
    for output_dir in output_dirs:
        problem = output_cleaner.FindProblem(output_dir)
        if problem != '':
            print('skipped\t' + output_dir + '\t' + problem)
            continue
        size = sum(output_cleaner.DirSize(d) for d in output_cleaner.IntermediateDirs(output_dir))
        total += size
        if delete:
            output_cleaner.RemoveIntermediateFiles(output_dir)
        print(('cleaned' if delete else 'finished') + '\t' + output_dir + '\t' + str(round(size / 1e6)) + ' MB')
    print(('Removed: ' if delete else 'Nothing was removed. With --delete, this would free ') + str(round(total / 1e9, 2)) + ' GB')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description = __doc__)
    parser.add_argument('output_dirs', nargs = '+')
    parser.add_argument('--delete', action = 'store_true', help = 'remove the files; without it, the script only shows what it would do')
    args = parser.parse_args()
    main(args.output_dirs, args.delete)
