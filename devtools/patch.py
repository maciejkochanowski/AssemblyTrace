"""Apply exact text replacements: python patch.py spec.json
spec: [{"file": path, "old": text, "new": text}, ...]; every old must occur exactly once."""
import json, sys
from pathlib import Path
spec = json.loads(Path(sys.argv[1]).read_text(encoding='utf-8'))
texts = {}
for item in spec:
    p = item['file']
    t = texts.get(p) or Path(p).read_text(encoding='utf-8')
    n = t.count(item['old'])
    if n != 1:
        sys.exit(f'{p}: old text found {n} times: {item["old"][:80]!r}')
    texts[p] = t.replace(item['old'], item['new'])
for p, t in texts.items():
    Path(p).write_text(t, encoding='utf-8', newline='\n')
    print('patched', p)
