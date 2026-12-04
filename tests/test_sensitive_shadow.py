"""Shadow orchestration tests: isolated output, no source cleanup, no fake progress."""
import importlib.util
from pathlib import Path
from types import SimpleNamespace
import h5py
import pytest

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('sensitive_shadow',ROOT/'meteor/consensus/run_sensitive_shadow.py')
shadow=importlib.util.module_from_spec(spec)
spec.loader.exec_module(shadow)


def test_cleanup_is_limited_to_own_regular_files(tmp_path):
    day=tmp_path/'20261204';day.mkdir()
    own=day/'sensitive-1796380000000000-candidates.h5';own.touch()
    other=day/'rf1796380000.h5';other.touch()
    outside=tmp_path/'science.h5';outside.touch()
    link=day/'sensitive-1796380000000000-selection.h5';link.symlink_to(outside)
    redirected=tmp_path/'20261203';redirected.symlink_to(day,target_is_directory=True)
    shadow.retain_recent(tmp_path,now=10**12)
    assert not own.exists()
    assert other.exists() and outside.exists() and link.is_symlink()


def test_missing_data_does_not_write_completion(tmp_path,monkeypatch):
    monkeypatch.setattr(shadow,'StrictDigitalMetadataReader',lambda _:SimpleNamespace(get_bounds=lambda:(1,1796380000000000)))
    commands=[]
    monkeypatch.setattr(shadow,'execute',lambda command,**_:commands.append(command) or 75)
    args=SimpleNamespace(output=tmp_path/'shadow',raw=str(tmp_path/'raw'),mf=str(tmp_path/'mf'),bin_dir=tmp_path/'bin',controls_every=5)
    shadow.run(args)
    assert len(commands)==1
    assert not (args.output/'state.h5').exists()
    assert not list(args.output.glob('.sensitive-*'))


def test_completed_cursor_skips_export_before_raw_reads(tmp_path,monkeypatch):
    root=tmp_path/'shadow';root.mkdir();shadow.save_state(root/'state.h5',1796380000000000,2,0)
    monkeypatch.setattr(shadow,'StrictDigitalMetadataReader',lambda _:SimpleNamespace(get_bounds=lambda:(1,1796380000000000)))
    monkeypatch.setattr(shadow,'execute',lambda *_:pytest.fail('must not re-export unchanged input'))
    shadow.run(SimpleNamespace(output=root,raw=str(tmp_path/'raw'),mf=str(tmp_path/'mf'),bin_dir=tmp_path/'bin',controls_every=5))
    with h5py.File(root/'state.h5') as h:assert int(h['run_count'][()])==2


def test_nested_production_output_is_rejected(tmp_path):
    with pytest.raises(ValueError,match='separate'):
        shadow.run(SimpleNamespace(output=tmp_path/'mf'/'shadow',raw=str(tmp_path/'raw'),mf=str(tmp_path/'mf')))


def test_unit_shares_real_writer_lock_and_cannot_write_production_metadata():
    unit=(ROOT/'receiver/systemd/pansy-sensitive-shadow.service').read_text()
    assert 'PrivateTmp=false' in unit
    writable=next(x for x in unit.splitlines() if x.startswith('ReadWritePaths='))
    assert '/media/analysis/metadata' not in writable
    assert 'CPUQuota=50%' in unit and 'TimeoutStartSec=55' in unit


def test_selection_failure_retains_candidates_but_never_advances_state(tmp_path,monkeypatch):
    import subprocess
    monkeypatch.setattr(shadow,'StrictDigitalMetadataReader',lambda _:SimpleNamespace(get_bounds=lambda:(1,1796380000000000)))
    def execute(command,**_):
        if Path(command[0]).name=='raw_sensitive-x86_64':
            with h5py.File(command[2],'x') as h:h['marker']=1
        elif Path(command[0]).name=='select_sensitive-x86_64':
            raise subprocess.CalledProcessError(1,command)
        else:Path(command[2]).touch()
        return 0
    monkeypatch.setattr(shadow,'execute',execute)
    args=SimpleNamespace(output=tmp_path/'shadow',raw=str(tmp_path/'raw'),mf=str(tmp_path/'mf'),bin_dir=tmp_path/'bin',controls_every=0)
    with pytest.raises(subprocess.CalledProcessError):shadow.run(args)
    assert not (args.output/'state.h5').exists()
    assert len(list(args.output.glob('*/*-candidates.h5')))==1
    assert not list(args.output.glob('*/*-selection.h5'))
    assert not list(args.output.glob('.sensitive-*'))
    # Next run reuses the complete candidate file without reading raw again.
    def recover(command,**_):
        assert Path(command[0]).name=='select_sensitive-x86_64'
        assert Path(command[1]).exists()
        with h5py.File(command[2],'x') as h:h.attrs['head_candidates']=0
        return 0
    monkeypatch.setattr(shadow,'execute',recover)
    shadow.run(args)
    with h5py.File(args.output/'state.h5') as h:assert int(h['run_count'][()])==1


def test_isolated_launcher_overrides_repository_in_shared_config(tmp_path):
    import os
    import subprocess
    isolated=tmp_path/'isolated';isolated.mkdir()
    venv=tmp_path/'venv';(venv/'bin').mkdir(parents=True);(venv/'bin'/'activate').touch()
    config=tmp_path/'receiver.env'
    config.write_text(f'PANSY_RECEIVER_REPO={tmp_path}/production\nPANSY_PROCESSING_VENV={venv}\n')
    env=dict(os.environ,PANSY_PROCESSING_REPO_OVERRIDE=str(isolated),PANSY_RECEIVER_CONFIG=str(config))
    result=subprocess.run(['bash',str(ROOT/'receiver/scripts/pansy_processing_service.sh'),'/bin/pwd'],env=env,check=True,capture_output=True,text=True)
    assert Path(result.stdout.strip().splitlines()[-1]).resolve()==isolated.resolve()
