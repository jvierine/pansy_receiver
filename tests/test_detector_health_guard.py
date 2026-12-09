import importlib.util
from pathlib import Path
spec=importlib.util.spec_from_file_location('detector_guard',Path(__file__).parents[1]/'receiver/detector_health_guard.py')
guard=importlib.util.module_from_spec(spec);spec.loader.exec_module(guard)

def test_short_backlog_is_not_a_rollback_and_progress_is_never_reset():
    assert guard.decision(119,100,500)==(0.,False)
    assert guard.decision(150,0,100)==(100,False)
    assert guard.decision(150,100,219)==(100,False)
    assert guard.decision(150,100,220)==(100,True)
    assert guard.decision(150,500,100)==(100,False)
