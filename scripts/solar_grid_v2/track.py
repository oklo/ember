#!/usr/bin/env python3
"""Evolve one stellar mass from birth with a single uniform configuration.

    python3 -B scripts/solar_grid_v2/track.py CAMPAIGN MASS_HUNDREDTHS

The campaign's grid.json names the solver, the base configuration and the few
settings that differ from it. Every mass uses the same tables. The driver runs
the solver in CPU-budgeted segments and restarts from the last accepted model.
A failed segment gets a short, fixed ladder of responses: a healthy restart step, then smaller ones,
then any listed remedy whose pattern matches the stop reason. If the ladder is
exhausted the track is marked "needs attention" and the driver exits. It never
builds tables or adds per-checkpoint rules.
"""
import csv
import json
import os
from pathlib import Path
import re
import resource
import shutil
import signal
import subprocess
import sys
import time

BUDGET_STOPS = ('CPU budget', 'accepted-step budget', 'segment wall limit', 'requested age')
STEP_LADDER = (1., 0.1, 0.01, 0.001)   # multiples of a recent healthy accepted step


def read(path):
    return json.loads(Path(path).read_text())


def save(path, record):
    tmp = Path(str(path) + '.tmp')
    tmp.write_text(json.dumps(record, indent=1) + '\n')
    tmp.replace(path)


def last_row(path):
    try:
        with open(path, 'rb') as f:
            f.seek(0, 2)
            f.seek(max(0, f.tell() - 65536))
            lines = f.read().splitlines()
    except OSError:
        return None
    for line in reversed(lines):
        try:
            return json.loads(line)
        except ValueError:
            pass
    return None


def parse_config(text):
    out = {}
    for line in text.splitlines():
        if line.strip():
            key, value = line.split(' ', 1)
            out[key] = json.loads(value)
    return out


def write_config(path, values):
    Path(path).write_text(''.join(f'{k} {json.dumps(str(v))}\n' for k, v in values.items()))


class Track:
    def __init__(self, root, mass):
        self.root = Path(root).resolve()
        self.grid = read(self.root / 'grid.json')
        self.mass = mass
        self.dir = self.root / 'tracks' / f'm{mass:02d}'
        (self.dir / 'segments').mkdir(parents=True, exist_ok=True)
        self.state_path = self.dir / 'state.json'
        self.state = read(self.state_path) if self.state_path.exists() else dict(
            stage=0, applied=[], ladder=0, adopt=False, wall_seconds=0., cpu_seconds=0.,
            stops=0, failures=0, started_unix=time.time())
        self.config_path = self.dir / 'config.txt'
        if not self.config_path.exists():
            self.build_config()

    # configuration -------------------------------------------------------
    def build_config(self):
        g = self.grid
        cfg = parse_config(Path(g['base_config']).read_text())
        cfg.update(g['overrides'])
        cfg.update(g['birth'][f'{self.mass:02d}'])
        cfg['mass_Msun'] = f'{self.mass / 100:.2f}'
        for stage in g['stages'][:self.state['stage'] + 1]:
            cfg.update(stage.get('set', {}))
            for key in stage.get('unset', []):
                cfg.pop(key, None)
        for name in self.state['applied']:
            cfg.update(next(r for r in g['remedies'] if r['name'] == name)['set'])
        write_config(self.config_path, cfg)

    # bookkeeping ---------------------------------------------------------
    def segments(self):
        return sorted(p for p in (self.dir / 'segments').glob('[0-9]' * 4) if (p / 'completion.json').exists())

    def checkpoint(self):
        for seg in reversed(self.segments()):
            for name in ('final.checkpoint', 'latest.checkpoint'):
                p = seg / 'evolution' / name
                if p.exists():
                    return p, last_row(seg / 'evolution/history.jsonl')
        return None, None

    def healthy_step(self):
        """Largest of the last ten accepted steps. The solver's own next step can have collapsed against a wall."""
        steps = []
        for seg in reversed(self.segments()):
            try:
                lines = (seg / 'evolution/history.jsonl').read_text().splitlines()
            except OSError:
                continue
            for line in reversed(lines):
                try:
                    step = json.loads(line).get('step_years', 0)
                except ValueError:
                    continue
                if step > 0:   # a failed restart records a zero-step row; ten of those must not erase the scale
                    steps.append(step)
                if len(steps) == 10:
                    return max(steps)
        return max(steps, default=0)

    def event(self, **record):
        with (self.dir / 'events.jsonl').open('a') as f:
            f.write(json.dumps(dict(unix=time.time(), **record)) + '\n')

    def publish(self, phase, row=None, **extra):
        s = self.state
        elapsed = time.time() - s['started_unix']
        age = (row or {}).get('years', 0)
        save(self.dir / 'status.json', dict(
            mass_Msun=self.mass / 100, phase=phase, stage=self.grid['stages'][s['stage']]['name'],
            updated_unix=time.time(), age_yr=age, Teff_K=(row or {}).get('Teff_K'),
            accepted=(row or {}).get('accepted'), surface_X=(row or {}).get('surface_X'),
            surface_Z=(row or {}).get('surface_Z'), central_X=(row or {}).get('central_X'),
            elapsed_hours=elapsed / 3600, solver_wall_hours=s['wall_seconds'] / 3600,
            solver_cpu_hours=s['cpu_seconds'] / 3600, stops=s['stops'], failures=s['failures'],
            applied_remedies=s['applied'], stellar_years_per_elapsed_hour=age / max(elapsed / 3600, 1e-9),
            **extra))
        save(self.state_path, s)

    # one solver invocation -------------------------------------------------
    def run_segment(self, restart, row, step_scale):
        g = self.grid
        index = len(list((self.dir / 'segments').glob('[0-9]' * 4)))
        seg = self.dir / 'segments' / f'{index:04d}'
        seg.mkdir()
        shutil.copyfile(self.config_path, seg / 'config.txt')
        cmd = [g['binary'], '--lifetime', str(seg / 'config.txt'), str(g['target_age_years']), str(seg / 'evolution'),
               '--max-steps', '20000', '--cpu-seconds', str(g['segment_cpu_seconds'])]
        if restart:
            cmd += ['--restart', str(restart)]
            if step_scale and self.healthy_step() > 0:
                cmd += ['--restart-step-years', repr(max(self.healthy_step() * step_scale, 1.))]
        env = {k: v for k, v in os.environ.items() if not k.startswith('EMBER_')}
        if self.state['adopt'] and restart:
            env['EMBER_ADOPT_CHECKPOINT'] = '1'
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        begun = time.time()
        forced = None
        with (seg / 'run.log').open('wb') as log:
            child = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                                     env=env, start_new_session=True)
            save(seg / 'launch.json', dict(unix=begun, pid=child.pid, command=cmd, adopt=bool(env.get('EMBER_ADOPT_CHECKPOINT'))))
            while child.poll() is None:
                time.sleep(5)
                live = last_row(seg / 'evolution/history.jsonl') or row
                self.publish('running', live, segment=seg.name, pid=child.pid)
                if (self.root / 'STOP').exists() or (self.dir / 'STOP').exists():
                    forced = 'stop file'
                elif shutil.disk_usage(self.root).free < g['minimum_free_GiB'] * 2**30:
                    forced = 'disk reserve'
                elif time.time() - begun > g['segment_wall_seconds']:
                    forced = 'segment wall limit'
                if forced:
                    os.killpg(child.pid, signal.SIGTERM)
                    try:
                        child.wait(timeout=20)
                    except subprocess.TimeoutExpired:
                        os.killpg(child.pid, signal.SIGKILL)
                        child.wait()
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        cpu = after.ru_utime + after.ru_stime - before.ru_utime - before.ru_stime
        wall = time.time() - begun
        report = read(seg / 'evolution/report.json') if (seg / 'evolution/report.json').exists() else {}
        tail = (seg / 'run.log').read_text(errors='replace').strip().splitlines()[-1:] or ['']
        reason = forced or report.get('stop_reason') or tail[0]
        new = last_row(seg / 'evolution/history.jsonl')
        result = dict(segment=seg.name, exit_code=child.returncode, stop_reason=reason, cpu_seconds=cpu,
                      wall_seconds=wall, start=row, latest=new, restart_step_scale=step_scale,
                      remedies=list(self.state['applied']), stage=self.grid['stages'][self.state['stage']]['name'])
        save(seg / 'completion.json', result)
        self.state['wall_seconds'] += wall
        self.state['cpu_seconds'] += cpu
        self.state['stops'] += 1
        self.log_progress(result)
        return result

    def log_progress(self, r):
        path = self.dir / 'progress.csv'
        fresh = not path.exists()
        a, b = r['start'] or {}, r['latest'] or {}
        with path.open('a', newline='') as f:
            w = csv.writer(f)
            if fresh:
                w.writerow(['segment', 'unix_end', 'stage', 'accepted_from', 'accepted_to', 'age_from_yr', 'age_to_yr',
                            'Teff_K', 'surface_X', 'surface_Z', 'cpu_s', 'wall_s', 'elapsed_h', 'stop_reason'])
            w.writerow([r['segment'], f'{time.time():.0f}', r['stage'], a.get('accepted', 0), b.get('accepted', ''),
                        a.get('years', 0), b.get('years', ''), b.get('Teff_K', ''), b.get('surface_X', ''),
                        b.get('surface_Z', ''), f"{r['cpu_seconds']:.0f}", f"{r['wall_seconds']:.0f}",
                        f"{(time.time() - self.state['started_unix']) / 3600:.3f}", r['stop_reason'][:160]])

    # policy -----------------------------------------------------------------
    def stage_done(self, row):
        until = self.grid['stages'][self.state['stage']].get('until')
        if not until or not row:
            return False
        return all(row.get(k, float('inf')) <= v for k, v in until.get('max', {}).items()) and \
            all(row.get(k, float('-inf')) >= v for k, v in until.get('min', {}).items())

    def next_remedy(self, reason):
        for r in self.grid['remedies']:
            if r['name'] not in self.state['applied'] and re.search(r['match'], reason):
                return r
        return None

    def run(self):
        s = self.state
        while True:
            restart, row = self.checkpoint()
            if self.stage_done(row):
                if s['stage'] + 1 >= len(self.grid['stages']):
                    self.publish('complete', row)
                    self.event(kind='complete', age_yr=row['years'], Teff_K=row['Teff_K'])
                    return 0
                s['stage'] += 1
                s['adopt'] = True
                s['ladder'] = 0
                self.build_config()
                self.event(kind='stage', stage=self.grid['stages'][s['stage']]['name'], age_yr=row['years'], Teff_K=row['Teff_K'])
            if s['adopt'] and not s['ladder']:
                s['ladder'] = 1   # after a configuration or solver change, propose a healthy step explicitly
            scale = STEP_LADDER[s['ladder'] - 1] if s['ladder'] else None
            r = self.run_segment(restart, row, scale)
            new = r['latest']
            advanced = bool(new) and new.get('years', 0) > (row or {}).get('years', -1)
            if advanced:
                s['adopt'] = False
            if r['stop_reason'] in ('stop file', 'disk reserve'):
                self.publish('paused: ' + r['stop_reason'], new or row)
                return 0
            if r['stop_reason'] in BUDGET_STOPS and (advanced or r['stop_reason'] == 'requested age'):
                s['ladder'] = 0
                continue
            # A failed stop. Accepted models before the failure are kept.
            s['failures'] += 1
            self.event(kind='failure', segment=r['segment'], reason=r['stop_reason'], advanced=advanced,
                       age_yr=(new or row or {}).get('years'), Teff_K=(new or row or {}).get('Teff_K'))
            if advanced and (new['accepted'] - (row or {}).get('accepted', 0)) >= 3:
                s['ladder'] = 0   # real progress: start the ladder again from the top
                continue
            remedy = self.next_remedy(r['stop_reason'])
            if remedy:
                s['applied'].append(remedy['name'])
                s['adopt'] = True
                s['ladder'] = 0
                self.build_config()
                self.event(kind='remedy', name=remedy['name'], reason=r['stop_reason'])
                continue
            if s['ladder'] < len(STEP_LADDER):
                s['ladder'] += 1
                continue
            s['ladder'] = 0
            self.publish('needs attention', new or row, reason=r['stop_reason'], segment=r['segment'])
            self.event(kind='needs attention', reason=r['stop_reason'], segment=r['segment'])
            return 2


if __name__ == '__main__':
    sys.exit(Track(sys.argv[1], int(sys.argv[2])).run())
