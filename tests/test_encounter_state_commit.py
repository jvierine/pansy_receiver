"""The raw scratch disk and metadata disk need not share a filesystem."""
import errno
from pathlib import Path
import h5py
from meteor_sensitive_grouping import commit_encounter_state

def test_state_commit_stages_on_destination_filesystem(tmp_path,monkeypatch):
    source_dir=tmp_path/'scratch';source_dir.mkdir()
    destination=tmp_path/'metadata';destination.mkdir()
    source=source_dir/'next.h5'
    with h5py.File(source,'w') as h:h['encounter_id']=42
    real_replace=Path.replace
    def replace(self,target):
        if self.parent!=Path(target).parent:raise OSError(errno.EXDEV,'cross-device link')
        return real_replace(self,target)
    monkeypatch.setattr(Path,'replace',replace)
    commit_encounter_state(source,destination)
    with h5py.File(destination/'encounters.h5') as h:assert h['encounter_id'][()]==42
    assert not list(destination.glob('*.partial'))
