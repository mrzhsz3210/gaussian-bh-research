"""Floating-point candidates only. Compile and run the three verifiers separately."""
from pathlib import Path
import sys

base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'one'))
s=(base/'one'/'derive.py').read_text(encoding='utf-8-sig')
s=s.replace('G[:,0]>=n//4','G[:,0]>=7').replace('t<.125','t<.109375')
s=s.replace('gap=scale*5-score','gap=scale*5.01-score')
s=s.replace('n=160','n=192')
exec(compile(s,'derive.py','exec'))
