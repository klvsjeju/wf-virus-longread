"""Check that "About this report" credits this repository without ezcharts installed."""
import importlib.util
from pathlib import Path
import sys
import types
import unittest

# report_branding imports dominate. Without it, use temporary stubs and remove them
# afterwards so later report-rendering tests still import the real package.
STUBS = ('dominate', 'dominate.tags', 'dominate.util')
stubbed = importlib.util.find_spec('dominate') is None
if stubbed:
    for name in STUBS:
        sys.modules[name] = types.ModuleType(name)
    sys.modules['dominate'].tags = sys.modules['dominate.tags']
    sys.modules['dominate.util'].raw = lambda value: value
try:
    spec = importlib.util.spec_from_file_location(
        'report_branding', Path(__file__).resolve().parents[1] / 'bin/report_branding.py')
    branding = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(branding)
finally:
    if stubbed:
        for name in STUBS:
            sys.modules.pop(name, None)


class Node:
    def __init__(self, *children, text=None):
        self.children = list(children)
        if text is not None:
            self.text = text


class CreditRepositoryTests(unittest.TestCase):
    def test_upstream_name_is_replaced_in_plain_and_wrapped_text(self):
        code = Node('epi2me-labs/wf-virus-longread')
        wrapped = Node(text='Produced by epi2me-labs/wf-virus-longread (0.3.3).')
        other = Node('epi2me-labs/wf-other stays unchanged')
        root = Node(Node('This report was produced using the ', code, ' nextflow workflow.'), wrapped, other)
        branding.credit_repository(root)
        self.assertEqual(code.children, ['klvsjeju/wf-virus-longread'])
        self.assertEqual(wrapped.text, 'Produced by klvsjeju/wf-virus-longread (0.3.3).')
        self.assertEqual(other.children, ['epi2me-labs/wf-other stays unchanged'])


if __name__ == '__main__':
    unittest.main()
