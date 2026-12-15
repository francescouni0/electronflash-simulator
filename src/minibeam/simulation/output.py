"""Stream subprocess output, including carriage-return progress updates."""
import codecs
from contextlib import nullcontext
import os
import subprocess


def output_chunks(stream):
    decoder = codecs.getincrementaldecoder('utf-8')(errors='replace')
    while True:
        chunk = os.read(stream.fileno(), 4096)
        if not chunk:
            break
        yield decoder.decode(chunk)
    tail = decoder.decode(b'', final=True)
    if tail:
        yield tail


def run_logged(command, cwd, env, log, resource_path=None):
    with subprocess.Popen(command, cwd=cwd, env=env, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT) as process:
        from minibeam.io.resources import ResourceRecorder
        recorder = ResourceRecorder(resource_path,pid=process.pid) if resource_path else nullcontext()
        # The sampler lives in the parent, so a native call holding the child's
        # Python GIL cannot prevent memory measurements during initialization.
        with recorder:
            for chunk in output_chunks(process.stdout):
                log.write(chunk)
                log.flush()
                print(chunk, end='', flush=True)
            return process.wait()
