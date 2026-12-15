"""Prepare a library of simulations from one definition file.

  python -m minibeam.simulation.library_batch configs/library/electronflash-open.json --output runs/library
  python -m minibeam.simulation.library_batch DEFINITION --output runs/library --check   (validate only)

A definition lists entries, each a run that generates its beam (kept in the
beam library) and replays it into water, with shared defaults. Every entry is
prepared for efsim-run in <output>/<name>; nothing is transported. Run the
command again after adding entries: entries already prepared with the same
settings are left alone, and an entry whose settings changed is refused.
"""
import argparse
import json
from pathlib import Path

from .beam_chain import REPO

RECORD = 'library-entry.json'
# How the work is split: changing these never changes the simulated physics, so an
# entry prepared with another split still counts as prepared.
SPLIT_KEYS = {'beam-jobs', 'replay-jobs', 'threads', 'replay-threads', 'job-workers'}


def _physics(settings):
    return {key: value for key, value in settings.items() if key not in SPLIT_KEYS}


def load(path):
    """The definition and its entries, each with the defaults applied."""
    data = json.loads(Path(path).read_text())
    if data.get('schema_version') != 1:
        raise ValueError(f'{path}: unsupported library definition (schema_version 1 expected)')
    defaults = data.get('defaults', {})
    names, entries = set(), []
    for entry in data.get('entries') or []:
        name = entry.get('name') or ''
        if not name or name != Path(name).name or name.startswith('.') or name in names:
            raise ValueError(f'{path}: entry names must be unique folder names, not {name!r}')
        names.add(name)
        entries.append(dict(name=name, settings={**defaults, **entry.get('settings', {})}))
    if not entries:
        raise ValueError(f'{path}: the definition has no entries')
    return data, entries


def check(path, repo=REPO):
    """Validate every entry without preparing anything."""
    from . import beam_chain
    _, entries = load(path)
    for entry in entries:
        if not beam_chain.is_chain(entry['settings']):
            raise ValueError(f"{entry['name']}: library entries generate their beam (beam-input new-beam)")
        beam_chain.check(entry['settings'], repo, entry['name'])
    return entries


def prepare(path, output, repo=REPO, only=()):
    """Prepare each entry not yet prepared; return (prepared, already prepared) names."""
    from . import beam_chain
    data, entries = load(path)
    unknown = set(only) - {entry['name'] for entry in entries}
    if unknown:
        raise ValueError(f'Not in {path}: {", ".join(sorted(unknown))}')
    check(path, repo)
    output = Path(output).expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)
    prepared, existing = [], []
    for entry in entries:
        if only and entry['name'] not in only:
            continue
        folder = output/entry['name']
        record = folder/RECORD
        if record.is_file():
            recorded = json.loads(record.read_text()).get('settings') or {}
            if _physics(recorded) != _physics(entry['settings']):
                raise ValueError(f"{entry['name']} was prepared with other settings. Remove {folder} "
                                 'to prepare it again.')
            if recorded != entry['settings']:
                print(f"{entry['name']}: already prepared with another job split; kept as it is", flush=True)
            existing.append(entry['name'])
            continue
        if folder.exists():
            raise FileExistsError(f'{folder} exists but is not a prepared library entry '
                                  '(an earlier preparation stopped?). Remove it and run again.')
        print(f"== {entry['name']}", flush=True)
        beam_chain.prepare(dict(settings=entry['settings']), repo, folder)
        record.write_text(json.dumps(dict(library=data.get('name'), definition=str(Path(path).resolve()),
                                          name=entry['name'], settings=entry['settings']), indent=2) + '\n')
        prepared.append(entry['name'])
    return prepared, existing


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('definition', type=Path)
    parser.add_argument('--output', type=Path, required=True, help='folder that receives one run per entry')
    parser.add_argument('--only', nargs='+', default=(), metavar='NAME', help='prepare only these entries')
    parser.add_argument('--check', action='store_true', help='validate the definition, prepare nothing')
    parser.add_argument('--repo', type=Path, default=REPO)
    args = parser.parse_args(argv)
    if args.check:
        entries = check(args.definition, args.repo)
        print(f'{len(entries)} entries are valid: {", ".join(entry["name"] for entry in entries)}')
        return
    prepared, existing = prepare(args.definition, args.output, args.repo, args.only)
    output = args.output.expanduser().resolve()
    print(f'Prepared {len(prepared)} entries in {output}' + (f'; {len(existing)} were already prepared' if existing else ''))
    print(f'Next: efsim-run send {output} user@cluster:/path/{output.name}, then efsim-run submit each entry there.')


if __name__ == '__main__':
    main()
