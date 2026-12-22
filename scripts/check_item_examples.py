"""Run as python -m scripts.check_item_examples --gate <historical public run root>."""
from argparse import ArgumentParser
from pathlib import Path
from omicsflow.item_bindings import example

SOURCES = {'RN09':'rnaseq_o19/run1/project/results','SC01':'sc_pbmc3k/run1/delivery'}


def main():
    parser=ArgumentParser()
    parser.add_argument('--gate', type=Path,default=Path('.cache/gate'))
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    guides={item:example(args.gate/relative,item) for item,relative in SOURCES.items()}
    for item,text in guides.items():
        path=Path('docs/evidence/readmes')/(item+'.md')
        if args.write:
            path.parent.mkdir(exist_ok=True,parents=True)
            path.write_text(text)
        if path.read_text()!=text:
            raise ValueError('Evidence changed for '+item)
        print(item,'verified against',SOURCES[item])


if __name__=='__main__':
    main()
