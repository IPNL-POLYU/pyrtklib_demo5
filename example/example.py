from pathlib import Path
import runpy

from pyrtklib5 import Arr1Dchar

def str2char(str):
    ret = Arr1Dchar(len(str))
    for i in range(len(str)):
        ret[i] = str[i]
    return ret

if __name__ == "__main__":
    # Keep this older entry point in sync with the post-processing example.
    runpy.run_path(str(Path(__file__).with_name("example_postpos.py")), run_name="__main__")
