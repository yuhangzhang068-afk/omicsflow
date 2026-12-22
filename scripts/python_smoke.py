"""Probe one Python environment. Return only controlled status codes to doctor."""
import ast
from importlib import metadata
import json
import re
import sys


def verify_distribution(dist,version,commit):
    if version:
        return dist.version==version
    if not re.fullmatch(r'[a-f0-9]{40}',commit):
        return False
    direct=json.loads(dist.read_text('direct_url.json') or '{}')
    return (direct.get('vcs_info',{}).get('commit_id')==commit or
            re.fullmatch(r'https://github.com/[\w.-]+/[\w.-]+/archive/'+commit+r'\.zip',
                         direct.get('url','')) is not None)


def probe(task):
    try:
        dist=metadata.distribution(task['package'])
        if not verify_distribution(dist,task['version'],task['commit']):
            return 'pin mismatch'
        syntax=ast.parse(task['imports'])
        if not syntax.body or not all(isinstance(n,(ast.Import,ast.ImportFrom)) for n in syntax.body):
            return 'invalid import'
        exec(compile(syntax,'<verified imports>','exec'),{})
        return 'imported'
    except metadata.PackageNotFoundError:
        return 'missing distribution'
    except ModuleNotFoundError as error:
        if error.name and re.fullmatch(r'[A-Za-z0-9_.]+',error.name):
            return 'missing module '+error.name
        return 'missing module'
    except Exception as error:
        return 'import error '+type(error).__name__


if __name__=='__main__':
    for task in json.loads(sys.argv[1]):
        print('OMICSFLOW_PROBE '+json.dumps([task['name'],probe(task)]),flush=True)
