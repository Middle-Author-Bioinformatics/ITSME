import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import io

import pytest

ROOT = Path(__file__).resolve().parents[1]


def executable(path, text):
    path.write_text('#!'+sys.executable+'\n'+text)
    path.chmod(0o755)


@pytest.mark.parametrize('name,thread_flag', [('update_blastdb.pl','num_threads'),('update_blastdb','num_cores'),('update_blastdb.pl','')])
def test_download_helper_accepts_installed_updater_and_compatible_options(tmp_path,name,thread_flag):
    tools = tmp_path/'tools'; tools.mkdir()
    trace = tmp_path/'trace.jsonl'
    archive = tmp_path/'taxonomy.tar.gz'
    with tarfile.open(archive,'w:gz') as tar:
        for filename in ['nodes.dmp','names.dmp','merged.dmp']:
            data=b'taxonomy fixture\n'; entry=tarfile.TarInfo(filename); entry.size=len(data)
            tar.addfile(entry,io.BytesIO(data))
    executable(tools/name,
        'import sys,pathlib,json\n'
        f'flag={thread_flag!r}\n'
        'if "--help" in sys.argv:\n print("--decompress "+("--"+flag if flag else "")); sys.exit(0)\n'
        f'with open({str(trace)!r},"a") as f: f.write(json.dumps(sys.argv[1:])+"\\n")\n'
        'assert "--blastdb_version" not in sys.argv\n'
        'for db in ["SSU_eukaryote_rRNA","ITS_eukaryote_sequences","LSU_eukaryote_rRNA"]: pathlib.Path(db+".nsq").write_text("index")\n')
    executable(tools/'curl',
        'import sys,pathlib,shutil,json\n'
        'url=sys.argv[-1]; out=pathlib.Path(sys.argv[sys.argv.index("--output")+1])\n'
        f'with open({str(trace)!r},"a") as f: f.write(json.dumps([url])+"\\n")\n'
        'if url.startswith("https://datacache."): sys.exit(22)\n'
        f'if "taxdump" in url: shutil.copyfile({str(archive)!r},out)\n'
        'else: out.write_text(">seed\\nACGT\\n")\n')
    env=dict(os.environ,PATH=str(tools)+':'+os.environ['PATH'])
    result=subprocess.run(['bash',str(ROOT/'setup_db.sh'),'--db-dir',str(tmp_path/'db'),'--threads','4'],env=env,text=True,capture_output=True)
    assert result.returncode == 0,result.stderr+result.stdout
    calls=[json.loads(line) for line in trace.read_text().splitlines()]
    invocation=next(row for row in calls if '--decompress' in row)
    assert not any('blastdb_version' in arg for arg in invocation)
    if thread_flag:
        assert invocation[invocation.index('--'+thread_flag)+1] == '4'
    else:
        assert not any('num_' in arg for arg in invocation)
    assert any(row[0].startswith('http://datacache.') for row in calls)
    assert (tmp_path/'db/ITSME_DATABASES.txt').is_file()


def test_unpaired_alias_is_recognized_without_claiming_single_only_support():
    result=subprocess.run(['bash',str(ROOT/'itsme.v2.sh'),'-U','additional.fq.gz','--version'],text=True,capture_output=True)
    assert result.returncode == 0 and result.stdout.strip() == '1.9.3'
    source=(ROOT/'itsme.v2.sh').read_text()
    assert 'Cannot read forward reads' in source and 'Cannot read reverse reads' in source


def test_seed_html_responses_are_rejected_before_blast_downloads(tmp_path):
    tools=tmp_path/'tools';tools.mkdir()
    executable(tools/'update_blastdb.pl','import sys\nprint("--num_threads --decompress")\n')
    executable(tools/'curl','import pathlib,sys\npathlib.Path(sys.argv[sys.argv.index("--output")+1]).write_text("<html>not a seed</html>")\n')
    env=dict(os.environ,PATH=str(tools)+':'+os.environ['PATH'])
    result=subprocess.run(['bash',str(ROOT/'setup_db.sh'),'--db-dir',str(tmp_path/'db')],env=env,text=True,capture_output=True)
    assert result.returncode != 0
    assert 'not FASTA' in result.stdout and not (tmp_path/'db/silva-euk-18s-id95.fasta').exists()


def test_batch_controller_selects_current_pipeline():
    source=(ROOT/'itsme_controller.sh').read_text()
    assert 'pwd)/itsme.v2.sh"' in source


def test_batch_controller_launches_readable_shell_script_without_chmod(tmp_path):
    entry=tmp_path/'itsme.v2.sh'; entry.write_text('#!/bin/bash\nexit 0\n');entry.chmod(0o644)
    reads=tmp_path/'reads';reads.mkdir()
    for mate in [1,2]:
        (reads/f'test_R{mate}_001.fastq.gz').write_text('placeholder')
    result=subprocess.run(['bash',str(ROOT/'itsme_controller.sh'),'-i',str(reads),'-o',str(tmp_path/'out'),
                           '--itsme',str(entry),'--dry-run'],text=True,capture_output=True)
    assert result.returncode == 0,result.stdout+result.stderr
    assert 'bash' in result.stdout and 'itsme.v2.sh' in result.stdout

