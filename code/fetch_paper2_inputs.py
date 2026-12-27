"""Fetch the input files that belong to Paper 2 of the series.

    python3 code/fetch_paper2_inputs.py

The programs in code/small_changes and code/tax_and_curvature read 26 files of Paper 2, Version 1.2.
This program downloads them from the public repository of Paper 2 into code/paper2_inputs and checks
the SHA-256 value of each. Files that are already there with the right value are not downloaded again.
Standard library only.
"""
from pathlib import Path
import hashlib
import urllib.request

BASE = ('https://raw.githubusercontent.com/tatashbar/'
        'aiyagari-unique-steady-state-dynamic-multiplicity/v1.2/')
FOLDER = Path(__file__).resolve().parent/'paper2_inputs'
# path below code/ in the repository of Paper 2, and below code/paper2_inputs/ here
FILES = {
    'annual/R104044.txt':
        '912dc4ea5c17534e3d18f7e22a70b38df377444ad05294116057cca4f73588cd',
    'annual/R104049.txt':
        '4ea98a0771a90bb1106d92145725a1cc66f79ee59b8dd4124ec9e4a8e983f776',
    'annual/tail.txt':
        '479a1ba136cc8a804321d605142a2053c97874a722f88be1a3e65fbe0ce68d6d',
    'annual/witness01.txt':
        '3cadd3ecfe98570798bb8c5ba977a00815cc9bfa250e222c90f5cb23c82e6dc4',
    'annual/witness10.txt':
        '8ccc463b1c8f5084452a42d215dcf490a3e9515fe960307cc62d9a5439f4d682',
    'benchmark/bounds.py':
        '9453076cab8594f8cab4957a62d5de3f43edbadb9b7c642912fac2afec222014',
    'benchmark/energy.py':
        '1c370a6d7c82e69e0eee8153d7ffaa68fbd1f5104f5083889560ff7a208d54c8',
    'benchmark/law.py':
        'd91b603b3aeb8a95a378d749bfcef6d27a164a9f84a206ef1a0992590ccbcb6c',
    'benchmark/local.py':
        'aab4dce2779dbd48bb3e78792adacfa5d8498861ed742f9baf4b78f1376eeac6',
    'benchmark/q3_0.txt':
        'c1967a7ca3916244ad48111d74145d3b14d3d719d563a3fd956589dfaf3f80ba',
    'benchmark/q3_1.txt':
        '69cc97540f6827f84bbff346b9495634ae682f23f239b0862528e0da29df4c4d',
    'benchmark/q4_0.txt':
        '4bee133fd051f06305964c0fbbb574d38a3e7a7eceac89c614f4493796dcb06e',
    'benchmark/q4_1.txt':
        '4d62890ef915530016600eb5fe42d65301fc38f6c7cf0fc104c45dbfe6527908',
    'benchmark/q5_0.txt':
        '626d27cbabe14adae7eb7d1763ad3003698e93842499b3184199ae50d17b4ffd',
    'benchmark/q5_1.txt':
        'cd31b839ec94c69aafe551b0da6289160aaf9aa964549a6b6e670919bb61fd23',
    'benchmark/R2_103900.txt':
        'ebe9d86f2db959bdf6efde3462d030726f451f1f7ed2945075b8f029a6d71bb3',
    'benchmark/R2_103902.txt':
        '4f3612344d4b55e2c887c1e3c0f9baf557f99e8b81bc706bce78ceaa9e0459ba',
    'benchmark/R3_103733.txt':
        '92c91ee075fb24b7c57dc8c9e35310b183bc42ced1e0157ada06e3715a378511',
    'benchmark/R3_103736.txt':
        '7d892a3a9105bad094a2736fe4189e9f009196533ac722d776b53723d840aeb8',
    'benchmark/R4_103552.txt':
        'f7bdf174d1229bf25725a37999c5f1052d2472e4a2dbd2fb729e6fd026f76882',
    'benchmark/R4_103555.txt':
        'cc33f466bf86e6f4310d0de6368d0c197a916c125c008fd404a46569cf67da16',
    'benchmark/R5_103360.txt':
        '44ab9f9fd05a9a43ff2e195d296e37a59212e78438d51044595c8a2ffedfbe69',
    'benchmark/R5_103364.txt':
        'beaea6db824612eac4425c71276e9448992a68c292c8786b35dfbdb54e7fb659',
    'benchmark/tails.py':
        'c52c3d5ac0df1a422059e51e9daaefc30c2c6edfe321b09b64d0c75fa82a9f0b',
    'benchmark/tails2_004.txt':
        '2e7012e0e195d558bd323aba75748a83769d02f021e1d68e31fcdd6d2f14587a',
    'benchmark/tails2_114.txt':
        'f60c3495a241d22ba7e4f9bc64d8ce2bea2a45b0c8c1d5a6714aa4f249c278d3',
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def missing():
    """Names of the input files that are not in place."""
    return [name for name in FILES if not (FOLDER/name).is_file()]


def main():
    fetched = 0
    for name, value in FILES.items():
        path = FOLDER/name
        if path.is_file() and digest(path.read_bytes()) == value:
            continue
        url = BASE+'code/'+name
        try:
            with urllib.request.urlopen(url, timeout=120) as answer:
                data = answer.read()
        except OSError as error:
            raise SystemExit(f'STOP: download failed: {url}\n{error}')
        if digest(data) != value:
            raise SystemExit(f'STOP: unexpected content (SHA-256 differs): {url}')
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        fetched += 1
        print('fetched', name, len(data), 'bytes', flush=True)
    print(f'PASS {len(FILES)} files in place, {fetched} fetched')


if __name__ == '__main__':
    main()
