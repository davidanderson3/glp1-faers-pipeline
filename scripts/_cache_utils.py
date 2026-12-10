#!/usr/bin/env python3
import gzip
import os
import pickle
import tempfile


def ensure_parent_dir(path):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)


def cache_is_fresh(cache_path, dependency_paths):
    if not cache_path or not os.path.exists(cache_path):
        return False
    cache_mtime = os.path.getmtime(cache_path)
    for dep in dependency_paths:
        if not dep:
            continue
        if not os.path.exists(dep):
            return False
        if os.path.getmtime(dep) > cache_mtime:
            return False
    return True


def load_gzip_pickle(cache_path):
    with gzip.open(cache_path, "rb") as f:
        return pickle.load(f)


def save_gzip_pickle(cache_path, payload):
    ensure_parent_dir(cache_path)
    tmp_fd, tmp_path = tempfile.mkstemp(prefix=".cache-", suffix=".pkl.gz", dir=os.path.dirname(cache_path) or None)
    os.close(tmp_fd)
    try:
        with gzip.open(tmp_path, "wb", compresslevel=1) as f:
            pickle.dump(payload, f, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp_path, cache_path)
    finally:
        if os.path.exists(tmp_path):
            os.unlink(tmp_path)


def load_or_build_gzip_pickle(cache_path, dependency_paths, builder):
    if cache_is_fresh(cache_path, dependency_paths):
        try:
            return load_gzip_pickle(cache_path)
        except (EOFError, OSError, pickle.UnpicklingError):
            pass
    payload = builder()
    save_gzip_pickle(cache_path, payload)
    return payload
