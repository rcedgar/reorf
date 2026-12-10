# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Portability

New / edited code should be portable to Linux and Windows now, and to macOS later, ask if there is pragmatic motivation to be Linux-only.

## Testing

Run all tests under WSL, build portable Linux binary in bin/reorf, ISA AVX2 (not later).

## Permissions

You (Claude) have permission to add, commit and push to the default branch.

## Directories

Write plans to `claude_plans/DESCRIPTIVE_NAME.md`.

Bash scripts in bash/, extension .bash.

Python script in py/, extension .py.

Write scripts assuming current directory is bash/, so repo paths are ../DIRNAME.
