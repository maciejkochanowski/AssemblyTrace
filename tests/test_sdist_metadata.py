"""sdist acceptance must inspect citation and source version, not just wheel."""
import pytest
from validation.check_sdist_readme import check_source_versions


@pytest.mark.parametrize('wrong',['none','CITATION.cff','pyproject.toml','PKG-INFO','src/assemblytrace/__init__.py'])
def test_all_source_metadata_must_agree_with_wheel(tmp_path,wrong):
    files={'CITATION.cff':'version: 1.0.0\n','pyproject.toml':'[project]\nname="assemblytrace"\nversion = "1.0.0"\n',
           'PKG-INFO':'Name: assemblytrace\nVersion: 1.0.0\n','src/assemblytrace/__init__.py':'__version__ = "1.0.0"\n'}
    for name,text in files.items():
        p=tmp_path/name;p.parent.mkdir(parents=True,exist_ok=True)
        p.write_text(text.replace('1.0.0','1.0.1') if wrong==name else text)
    checks=check_source_versions(tmp_path,'1.0.0')
    assert all(c['status']=='PASS' for c in checks)==(wrong=='none')
    if wrong!='none':assert any(c['file']==wrong and c['status']=='FAIL' for c in checks)
