#!/usr/bin/env python3
"""Bounded recovery of divergent automatic chunk-weight searches only."""
import functools
import inspect
import json
import time
from pathlib import Path

ERROR = 'Bond distance > max_reasonable_bond_distance:'

def guarded(original, record):
    signature = inspect.signature(original)
    @functools.wraps(original)
    def wrapper(self, *args, **kwargs):
        bound = signature.bind(self, *args, **kwargs)
        bound.apply_defaults()
        if not bound.arguments.get('optimize_weight', True):
            return original(*bound.args, **bound.kwargs)
        start = bound.arguments['start_trial_weight_value']
        coordinates = self.xray_structure.sites_cart().deep_copy()
        for attempt in range(4):
            trial = start/(10**attempt)
            bound.arguments['start_trial_weight_value'] = trial
            record(dict(event='trial_start', attempt=attempt, start_trial_weight=trial))
            try:
                result = original(*bound.args, **bound.kwargs)
            except RuntimeError as exc:
                if ERROR not in str(exc): raise
                # Retrying is permitted only if the chunk search did not commit
                # any divergent coordinates to its starting structure.
                current = self.xray_structure.sites_cart()
                if list(current) != list(coordinates):
                    raise RuntimeError('Chunk search changed starting coordinates; refusing retry') from exc
                record(dict(event='divergent_trial_rejected', attempt=attempt,
                            start_trial_weight=trial, error=str(exc).splitlines()[0]))
                if attempt==3: raise
            else:
                record(dict(event='automatic_search_success', attempt=attempt,
                            start_trial_weight=trial, selected_weight=self.weight_optimal))
                return result
    return wrapper

def main():
    import mmtbx.refinement.real_space.individual_sites as sites
    log = Path('automatic_weight_search.jsonl')
    def record(d):
        with log.open('a') as f:
            f.write(json.dumps(dict(d,time=time.time()))+'\n')
        if d['event']=='divergent_trial_rejected':
            print('Automatic weight trial diverged; restarting automatic search from unchanged coordinates.',flush=True)
    sites.box_refinement_manager.refine = guarded(sites.box_refinement_manager.refine, record)
    from iotbx.cli_parser import run_program
    from phenix.programs import real_space_refine
    run_program(real_space_refine.Program)

if __name__=='__main__': main()
