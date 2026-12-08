"""Questions to the user (reference temperature, target state, MELD sections).

Every question has a flag that answers it in advance, so batch jobs never wait: without a
terminal (a SLURM job) and without the flag, ``ask`` raises ``PromptError`` at once, naming
the flag and the choices. Questions go through ``input()``, which works in a terminal and in
Jupyter.
"""

import sys


class PromptError(RuntimeError):
    """A question needs an answer and no one can give it (no terminal, no flag)."""


def interactive():
    """True in a terminal or a Jupyter kernel."""
    try:
        from IPython import get_ipython
        shell = get_ipython()
        if shell is not None and getattr(shell, "kernel", None) is not None:
            return True
    except ImportError:
        pass
    return bool(sys.stdin is not None and sys.stdin.isatty())


def ask(question, *, parse=str, default=None, flag="", choices="", mode=None, out=print,
        required=False):
    """Ask ``question`` until ``parse`` accepts the answer (it raises ValueError otherwise).

    ``mode``: None = ask when interactive, else raise; True = always ask; False = never ask
    (take ``default``, or raise if there is none). ``required``: never fall back to
    ``default`` without asking (scientific choices such as the reference temperature).
    """
    can_ask = interactive() if mode is None else bool(mode)
    if not can_ask:
        if default is not None and mode is False and not required:
            return parse(default) if isinstance(default, str) else default
        hint = f" Pass {flag}." if flag else ""
        raise PromptError(f"{question.rstrip(': ')} needs an answer, and there is no terminal "
                          f"to ask on.{hint}" + (f"\n{choices}" if choices else ""))
    if choices:
        out(choices)
    suffix = f" [{default}]" if default is not None else ""
    while True:
        answer = input(f"{question}{suffix}: ").strip()
        if not answer and default is not None:
            answer = default
        if isinstance(answer, str) and not answer:
            out("  please answer")
            continue
        try:
            return parse(answer) if isinstance(answer, str) else answer
        except ValueError as exc:
            out(f"  {exc}")


def ask_yes(question, *, default=False, mode=None, assume_yes=False, flag="--yes", out=print):
    """Yes/no question; ``assume_yes`` answers yes without asking."""
    if assume_yes:
        return True

    def parse(text):
        t = text.strip().lower()
        if t in ("y", "yes"):
            return True
        if t in ("n", "no"):
            return False
        raise ValueError("answer y or n")
    return ask(question, parse=parse, default="y" if default else "n", flag=flag, mode=mode,
               out=out)
