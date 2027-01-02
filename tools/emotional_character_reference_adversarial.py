#!/usr/bin/env python3
"""Fail-closed adversaries of the exact source's real emitted evidence."""
import pathlib
import re
import sys
import tempfile

from emotional_character_reference import parse, parse_motion

def main(source):
    text=pathlib.Path(source).read_text()
    rows=[
        ("negative_motion_bound",r'(CHARACTER_MOTION_BOUND 0 )([^\s]+)',r'\1-\2',parse_motion),
        ("nonfinite_motion_bound",r'(CHARACTER_MOTION_BOUND 0 )([^\s]+)',r'\1inf',parse_motion),
        ("duplicate_motion_bound",r'(CHARACTER_MOTION_BOUND 0 [^\s]+)',r'\1\n\1',parse_motion),
        ("missing_motion_bound",r'CHARACTER_MOTION_BOUND 0 [^\s]+\n','',parse_motion),
        ("duplicate_motion_pole",r'(CHARACTER_MOTION_POLE 0 \d+ [^\n]+)',r'\1\n\1',parse_motion),
        ("missing_motion_pole",r'CHARACTER_MOTION_POLE 0 \d+ [^\n]+\n','',parse_motion),
        ("wrong_motion_pole_index",r'(CHARACTER_MOTION_POLE 0 )\d+',r'\g<1>0',parse_motion),
        ("negative_case_motion",r'(CHARACTER_CASE 0 [^\n]+ pole_motion=)([^\s]+)',r'\1-\2',parse),
        ("duplicate_case_record",r'(CHARACTER_CASE 0 [^\n]+)',r'\1\n\1',parse),
        ("duplicate_axis_record",r'(CHARACTER_AXES 0 original [^\n]+)',r'\1\n\1',parse),
        ("missing_base_pole",r'CHARACTER_POLE 0 original 120 [^\n]+\n','',parse),
        ("missing_case_record",r'CHARACTER_CASE 0 [^\n]+\n','',parse),
    ]
    # Untampered parses must succeed, so a blanket rejection cannot pass.
    parse(source);parse_motion(source)
    with tempfile.TemporaryDirectory() as d:
        for name,pattern,replacement,checker in rows:
            altered,n=re.subn(pattern,replacement,text,count=1)
            assert n==1,name
            path=pathlib.Path(d)/"adversary.log";path.write_text(altered)
            try: checker(path)
            except (AssertionError, ValueError, KeyError, OverflowError):
                print(f"REFUSED {name}")
            else: raise AssertionError(f"accepted corrupted evidence: {name}")
    print(f"All {len(rows)} corrupted evidence variants refused; canonical parsed")
if __name__=="__main__":main(sys.argv[1])
