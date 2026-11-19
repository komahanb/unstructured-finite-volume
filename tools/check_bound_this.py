#!/usr/bin/env python3
"""A procedure on an object is a binding of the object's type.

Refuses a function or subroutine whose first dummy argument is `this`
unless a type of the same file binds it (procedure, generic or final).
`this` names the object of a method: a procedure that takes it and is
not bound is the procedural spelling of a method, called as
`f(this, ...)` rather than `this % f(...)`.

    usage: check_bound_this.py <tree> [directories...]

The procedures that existed when the rule was made are listed in
tools/unbound_this.txt, one `path:name` a line. The list may only
shrink: a procedure not on it is refused, and an entry no longer found
is refused until it is deleted from the list, so that a binding made
is recorded at once.

A helper that no extension replaces is bound `private, non_overridable`,
so that `this % helper(...)` is resolved when it is compiled, as a
direct call, and costs a hot loop nothing over `helper(this, ...)`.

Interface bodies (abstract or deferred interfaces) are not procedures
and are skipped. An `#include` is read in place, with the macros of the
including file's `#define` lines substituted, so a kernel written once
in an include file is checked under the names it is compiled as.
"""
import os
import re
import sys

PROCEDURE = re.compile(
    r'^\s*(?:(?:pure|impure|elemental|recursive|module|non_recursive)\s+)*'
    r'(?:(?:integer|logical|real|complex|character|type|class)\b[^:]*?\s+)?'
    r'(subroutine|function)\s+([a-z_][a-z0-9_]*)\s*\(\s*this\s*[,)]', re.I)
BINDING = re.compile(r'^\s*(procedure|generic|final)\b(.*)$', re.I)
DEFINE = re.compile(r'^\s*#\s*define\s+([A-Za-z_]\w*)\s+(\S+)')
INCLUDE = re.compile(r'^\s*#\s*include\s+"([^"]+)"')
INTERFACE_OPEN = re.compile(r'^\s*(abstract\s+)?interface\b', re.I)
INTERFACE_CLOSE = re.compile(r'^\s*end\s*interface\b', re.I)


def joined_lines(path, macros=None, depth=0):
    """The file's lines, comments stripped, continuations merged, includes
    read in place with the current macros substituted."""
    macros = dict(macros or {})
    out = []
    folder = os.path.dirname(path)
    with open(path, errors='replace') as handle:
        raw = handle.read().splitlines()
    pending = ''
    for line in raw:
        define = DEFINE.match(line)
        if define:
            macros[define.group(1)] = define.group(2)
            continue
        include = INCLUDE.match(line)
        if include and depth < 4:
            inner = os.path.join(folder, include.group(1))
            if os.path.exists(inner):
                out.extend(joined_lines(inner, macros, depth + 1))
            continue
        if line.lstrip().startswith('#'):
            continue
        code = re.sub(r"!.*", '', line) if "'" not in line and '"' not in line else line.split('!')[0]
        for name, value in macros.items():
            code = re.sub(r'\b%s\b' % re.escape(name), value, code)
        code = code.rstrip()
        if code.endswith('&'):
            pending += code[:-1] + ' '
            continue
        code = pending + re.sub(r'^\s*&', '', code)
        pending = ''
        out.append(code)
    return out


def bound_names(lines):
    names = set()
    for line in lines:
        match = BINDING.match(line)
        if not match:
            continue
        rest = match.group(2)
        rest = rest.split('::', 1)[1] if '::' in rest else rest
        for item in rest.split(','):
            item = item.strip()
            if not item:
                continue
            if '=>' in item:
                names.update(n.strip().lower() for n in item.split('=>')[1].split(','))
                names.add(item.split('=>')[1].strip().lower())
            else:
                names.add(item.lower())
    # a generic's list continues after its first target
    for line in lines:
        match = re.match(r'^\s*generic\b.*=>(.*)$', line, re.I)
        if match:
            names.update(n.strip().lower() for n in match.group(1).split(','))
    return names


def unbound(path):
    lines = joined_lines(path)
    names = bound_names(lines)
    refused = []
    depth = 0
    for number, line in enumerate(lines, 1):
        if INTERFACE_OPEN.match(line):
            depth += 1
            continue
        if INTERFACE_CLOSE.match(line):
            depth = max(depth - 1, 0)
            continue
        if depth:
            continue
        match = PROCEDURE.match(line)
        if match and match.group(2).lower() not in names:
            refused.append((match.group(1).lower(), match.group(2)))
    return refused


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else '.'
    folders = sys.argv[2:] or ['src']
    found = []
    for folder in folders:
        for base, _, files in os.walk(os.path.join(root, folder)):
            for name in sorted(files):
                if name.endswith('.f90'):
                    path = os.path.join(base, name)
                    found.extend((os.path.relpath(path, root), kind, proc) for kind, proc in unbound(path))
    listed = set()
    listing = os.path.join(root, 'tools', 'unbound_this.txt')
    if os.path.exists(listing):
        with open(listing) as handle:
            listed = {l.strip() for l in handle if l.strip() and not l.startswith('#')}
    present = {'%s:%s' % (path, proc) for path, _, proc in found}
    new = [(path, kind, proc) for path, kind, proc in found if '%s:%s' % (path, proc) not in listed]
    stale = sorted(l for l in listed if l not in present and l.split(':')[0].split('/')[0] in folders)
    for path, kind, proc in new:
        print('   %s: %s %s(this, ...) is not a binding' % (path, kind, proc))
    for entry in stale:
        print('   %s: bound now; delete it from tools/unbound_this.txt' % entry)
    if new or stale:
        print(' FAIL : a procedure that takes this is a binding of its type, called as this %% name(...)'
              ' (%d new, %d listed entries stale)' % (len(new), len(stale)))
        return 1
    print(' PASS : every procedure that takes this is a binding of its type (%d listed, to be bound)' % len(present))
    return 0


if __name__ == '__main__':
    sys.exit(main())
