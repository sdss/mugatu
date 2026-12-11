import sys
import argparse
import os
import glob


from sdssdb.peewee.sdss5db import targetdb
from mugatu.designs_to_targetdb import field_from_file
from mugatu.exceptions import MugatuError, MugatuWarning


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        prog=os.path.basename(sys.argv[0]),
        description='In a batch, validate a set of designs')
    parser.add_argument('-p', '--plan', dest='plan',
                        type=str, help='name of RS plan',
                        required=True)
    parser.add_argument('-f', '--fieldids', dest='fieldids', nargs='+',
                        help='field_ids to replace)',
                        type=int, required=False)

    args = parser.parse_args()
    plan = args.plan
    fieldids = args.fieldids

    targetdb.database.set_profile("operations")

    # get the files with designs
    path = f'/uufs/chpc.utah.edu/common/home/sdss/sdss6work/sandbox/robostrategy/{plan}/targets/'
    files = glob.glob(f'{path}field*.fits')

    if fieldids is not None:
        file = os.path.join(path, f'field-{fieldids[0]}.fits')
        if os.path.exists(file):
            field_from_file(file, plan=plan)
    else:
        toggled = [f for f in files if "toggle" in f]
        for t in toggled:
            files.remove(t)
        for file in files:
            field_from_file(file, plan=plan)
        for t in toggled:
            field_from_file(t.replace("_toggled", ""), plan=plan, toggle=True)
