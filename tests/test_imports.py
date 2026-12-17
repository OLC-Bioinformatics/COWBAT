#!/usr/bin/env python

"""
Test the imports of all Python files in the repository.
"""
import os
import importlib
import pytest

LEGACY_MODULES = {
    'cowbat.assembly_pipeline',
    'cowbat.assembly_typing',
    'cowbat.validation.validate_cowbat',
}


def find_python_files(directory):
    """
    Recursively find all Python files in the given directory.

    Args:
        directory: Path to search for Python files
    """
    python_files = []
    for root, _, files in os.walk(directory):
        for f in files:
            if f.endswith('.py'):
                python_files.append(os.path.join(root, f))
    return python_files


@pytest.mark.parametrize("filepath", find_python_files('cowbat'))
def test_imports(filepath):
    """
    Test the imports of each Python file.

    Args:
        filepath: Path to the Python file to test
    """
    # Convert file path to module path
    module_path = os.path.splitext(filepath.replace(os.sep, '.'))[0]
    if module_path.startswith('.'):
        module_path = module_path[1:]

    if module_path in LEGACY_MODULES:
        pytest.skip('Legacy scripts are not part of the supported workflows')

    try:
        importlib.import_module(module_path)
    except ImportError as exc:
        pytest.fail(f"Failed to import {module_path}: {exc}")
