"""The commands a shell script runs, with its variables and loops spelled out.

Workflow scripts often name their files through variables (``prev=$out``) and
loops (``for r in 1 2; do ... done``), so their command lines alone do not say
which project file a step read or wrote. This module follows the script the
way the shell would for the constructs that decide file names, without running
anything: plain assignments, ``$VAR`` and ``${VAR}``, integer arithmetic
``$(( ))``, ``$(basename ...)`` and ``$(dirname ...)``, ``for`` loops over
words or over globs matched against the project's files, and both branches of
``if``. Anything else (other command substitutions, ``while`` loops, sourced
files) is left as written, and a variable assigned from it becomes unknown,
so its uses stay unexpanded rather than wrong.
"""
from __future__ import annotations

import fnmatch
import re

ASSIGN = re.compile(r'^(?:export\s+|local\s+|readonly\s+)?([A-Za-z_][A-Za-z0-9_]*)=(.*)$')
FOR = re.compile(r'^for\s+([A-Za-z_][A-Za-z0-9_]*)\s+in\s+(.*)$')
VAR = re.compile(r'\$\{([A-Za-z_][A-Za-z0-9_]*)\}|\$([A-Za-z_][A-Za-z0-9_]*)')
ARITH = re.compile(r'\$\(\(([^()]*)\)\)')
SUBST = re.compile(r'\$\((basename|dirname)\s+([^()]*)\)')
MAX_ITER = 1000


def _split(line):
    """Segments of a logical line split at ';' outside quotes, with 'do'/'then'/'else' heads separated."""
    out, buf, q = [], [], None
    depth = 0
    for i, ch in enumerate(line):
        if q:
            buf.append(ch)
            if ch == q:
                q = None
            continue
        if ch in '\'"':
            q = ch
        elif ch == '(':
            depth += 1
        elif ch == ')':
            depth = max(0, depth - 1)
        if ch == ';' and depth == 0 and not (i + 1 < len(line) and line[i + 1] == ';'):
            out.append(''.join(buf).strip()); buf = []
            continue
        buf.append(ch)
    out.append(''.join(buf).strip())
    segs = []
    for s in out:
        while True:
            m = re.match(r'^(do|then|else|\{)\s+(.*)$', s)
            if not m:
                break
            segs.append(m.group(1)); s = m.group(2).strip()
        if s:
            segs.append(s)
    return segs


class _Env:
    def __init__(self, files):
        self.vars = {}
        self.files = files

    def expand(self, s):
        """Variables, arithmetic and basename/dirname substituted; None where an unknown construct decides."""
        def var(m):
            name = m.group(1) or m.group(2)
            return self.vars[name] if name in self.vars else m.group(0)
        for _ in range(3):
            s2 = SUBST.sub(lambda m: self._subst(m.group(1), self.expand_simple(m.group(2))), s)
            s2 = ARITH.sub(lambda m: self._arith(m.group(1)), s2)
            s2 = VAR.sub(var, s2)
            if s2 == s:
                break
            s = s2
        return s

    def expand_simple(self, s):
        return VAR.sub(lambda m: self.vars.get(m.group(1) or m.group(2), m.group(0)), s)

    @staticmethod
    def _subst(fn, arg):
        parts = arg.strip().strip('"\'').split()
        if not parts or '$' in parts[0]:
            return f'$({fn} {arg})'
        p = parts[0].rstrip('/')
        if fn == 'dirname':
            return p.rsplit('/', 1)[0] if '/' in p else '.'
        base = p.rsplit('/', 1)[-1]
        if len(parts) > 1 and base.endswith(parts[1]) and base != parts[1]:
            base = base[:-len(parts[1])]
        return base

    def _arith(self, expr):
        e = VAR.sub(lambda m: self.vars.get(m.group(1) or m.group(2), 'x'), expr)
        e = re.sub(r'\b([A-Za-z_][A-Za-z0-9_]*)\b', lambda m: self.vars.get(m.group(1), 'x'), e)
        if re.fullmatch(r'[\d\s+\-*/%()]+', e):
            try:
                return str(int(eval(e.replace('/', '//'), {'__builtins__': {}})))
            except Exception:
                pass
        return f'$(({expr}))'

    def words(self, text):
        """Words of a for-list, globs matched against project files by their trailing path components."""
        out = []
        for w in self.expand(text).split():
            w = w.strip('"\'')
            if any(c in w for c in '*?[') and '$' not in w:
                parts = [p for p in w.split('/') if p not in ('', '.')]
                hit = []
                for k in range(len(parts), 1 if len(parts) > 1 else 0, -1):
                    pat = '/'.join(parts[-k:])
                    hit = sorted(f for f in self.files if f.count('/') >= k - 1
                                 and fnmatch.fnmatchcase('/'.join(f.split('/')[-k:]), pat))
                    if hit:
                        prefix = '/'.join(parts[:-k])
                        hit = [(prefix + '/' if prefix else '') + '/'.join(f.split('/')[-k:]) for f in hit]
                        break
                out.extend(hit if hit else [w])
            else:
                out.append(w)
        return out


def _blocks(segs):
    """Nested structure: ('cmd', line, text) | ('for', line, var, words, body) | ('if', line, cond, branches)."""
    pos = 0

    def parse(end_words):
        nonlocal pos
        items = []
        while pos < len(segs):
            line, s = segs[pos]
            head = s.split(None, 1)[0] if s else ''
            if head in end_words:
                return items, head
            pos += 1
            m = FOR.match(s)
            if m:
                if pos < len(segs) and segs[pos][1] == 'do':
                    pos += 1
                body, _ = parse(('done',))
                pos += 1
                items.append(('for', line, m.group(1), m.group(2), body))
            elif head in ('if', 'elif'):
                if pos < len(segs) and segs[pos][1] == 'then':
                    pos += 1
                branches = []
                while True:
                    body, stop = parse(('else', 'elif', 'fi'))
                    branches.append(body)
                    if stop == 'elif':
                        pos += 1                 # the elif condition starts a branch of its own
                        if pos < len(segs) and segs[pos][1] == 'then':
                            pos += 1
                        continue
                    pos += 1
                    if stop in ('fi', None):
                        break
                items.append(('if', line, s, branches))
            elif head in ('while', 'until'):
                if pos < len(segs) and segs[pos][1] == 'do':
                    pos += 1
                body, _ = parse(('done',))
                pos += 1
                items.append(('loop', line, s, body))
            elif head in ('do', 'then', '{', '}', 'done', 'fi', 'esac', 'else'):
                continue
            else:
                items.append(('cmd', line, s))
        return items, None

    items, _ = parse(())
    return items


def expand_script(lines, files):
    """Commands of a script with variables and loops spelled out.

    ``lines``: (line number, logical line) in order, comments removed; ``files``: the project's relative
    paths (for globs). Returns [{'line': n, 'command': text}] in execution order.
    """
    segs = [(n, s) for n, text in lines for s in _split(text)]
    env = _Env(files)
    out = []

    def run(items, budget=[0]):
        for it in items:
            budget[0] += 1
            if budget[0] > 200_000:
                return
            kind = it[0]
            if kind == 'cmd':
                _, line, s = it
                m = ASSIGN.match(s)
                if m:
                    val = m.group(2).strip()
                    quoted = len(val) >= 2 and val[0] == val[-1] and val[0] in '"\''
                    bare = re.sub(r'\$\(\([^()]*\)\)|\$\([^()]*\)', '', val)
                    if quoted or not re.search(r'\s', bare):
                        if quoted:
                            val = val[1:-1]
                        v = env.expand(val)
                        if '$(' in v or '`' in v:
                            env.vars.pop(m.group(1), None)
                        else:
                            env.vars[m.group(1)] = v
                        continue
                out.append({'line': line, 'command': env.expand(s)})
            elif kind == 'for':
                _, line, var, words, body = it
                ws = env.words(words)
                for w in ws[:MAX_ITER]:
                    env.vars[var] = w
                    run(body)
            elif kind == 'if':
                _, line, cond, branches = it
                out.append({'line': line, 'command': env.expand(cond)})
                for b in branches:
                    run(b)
            elif kind == 'loop':
                _, line, cond, body = it
                out.append({'line': line, 'command': env.expand(cond)})
                run(body)

    run(_blocks(segs))
    return out
