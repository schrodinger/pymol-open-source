"""Cross-link restraints of integrative/hybrid methods (IHM) entries.

IHMCIF lists the cross-links that restrained the modeling in
``_ihm_cross_link_restraint``. The C++ ``_cmd.ihm_crosslinks`` reads them,
puts each end on the atom or bead of its residue in each state, and shows
them as distance objects colored by whether they are satisfied.
"""

from __future__ import annotations

import sys
from typing import NamedTuple

from pymol import CmdException
from pymol.cmd import _cmd

cmd = sys.modules["pymol.cmd"]


class CrossLinkCount(NamedTuple):
    """Cross-links (restraint groups) of one state."""
    satisfied: int
    violated: int
    missing: int  # an end has no atom or bead in this state


class NoCrossLinks(CmdException):
    """The entry has no cross-link restraints, or none for ``chain``."""

    def __init__(self, message: str, chain: str = '') -> None:
        super().__init__(message)
        self.chain = chain


def _plural(n: int, noun: str) -> str:
    return f'{n} {noun}' + ('' if n == 1 else 's')


def _summary(counts: list[CrossLinkCount], group: str) -> str:
    """Like "218 of 291 cross-links satisfied in each state, shown in g"."""
    low = min(c.satisfied for c in counts)
    high = max(c.satisfied for c in counts)
    each = ('' if len(counts) == 1 else
            ' in each state' if low == high else ' per state')
    satisfied = str(low) if low == high else f'{low}-{high}'
    return (f'{satisfied} of {sum(counts[0])} cross-links satisfied{each}, '
            f'shown in {group}')


def show_crosslinks(code: str, obj: str, contents: bytes, chain: str = '',
                    _self=cmd) -> list[CrossLinkCount]:
    """Show the cross-links of an IHM entry on its loaded model as distance
    objects <obj>_xl_satisfied and <obj>_xl_violated, grouped under
    <obj>_crosslinks. Objects from an earlier call are replaced.

    :param code: entry, for messages
    :param obj: molecular object of the entry
    :param contents: mmCIF or BinaryCIF file contents
    :param chain: asym IDs; keep restraints with either end in them
    :return: satisfied, violated and missing cross-links per state
    :raises NoCrossLinks: if there are none, or none for chain
    """
    with _self.lockcm:
        restraints, pseudo_sites, counts = _cmd.ihm_crosslinks(
            _self._COb, obj, contents, chain)
    if pseudo_sites:
        print(f' IHM: skipping {_plural(pseudo_sites, "cross-link")} to'
              ' pseudo sites')
    if not restraints:
        raise NoCrossLinks(f'no cross-link restraints in {code}')
    if not counts:
        raise NoCrossLinks(f'no cross-links for chain {chain}', chain)
    counts = [CrossLinkCount(*c) for c in counts]
    print(' IHM: ' + _summary(counts, obj + '_crosslinks'))
    return counts
