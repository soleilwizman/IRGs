"""Use eng-tools/pypaper to check the inline author-year links against the bibliography."""
import re
import tempfile
from pathlib import Path
from pypaper.latex_tools import extract_citation_keys_from_latex

s=Path(__file__).with_name('IRGs.tex').read_text()
# PyPaper recognizes cite commands. Project the existing author-year hyperlinks
# to citation commands in a temporary file without changing the printed format.
with tempfile.TemporaryDirectory() as tmp:
    f=Path(tmp)/'citations.tex'
    f.write_text(re.sub(r'\\hyperlink\{(ref\d+)\}\{[^}]+\}',r'\\cite{\1}',s))
    keys=set(extract_citation_keys_from_latex(str(f)))
targets=re.findall(r'\\hypertarget\{(ref\d+)\}',s)
if not keys or keys!=set(targets) or len(targets)!=len(keys):
    raise ValueError((keys-set(targets),set(targets)-keys,len(targets),len(keys)))
print(len(keys),'unique cited references, no missing or duplicate targets')

