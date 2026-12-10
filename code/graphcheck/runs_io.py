"""The replay records are stored in two ordered parts, each under 10 MB:
runs-1.csv holds graph files 0-2239 and runs-2.csv files 2240-4479, each with the
same header line. Joined in order with the second header dropped, they are byte for
byte the output of ./streams (161,280 records)."""
import csv, io
PARTS = ('runs-1.csv', 'runs-2.csv')


def joined_bytes(folder='.'):
    out, head = [], None
    for name in PARTS:
        data = open(f'{folder}/{name}', 'rb').read()
        first, rest = data.split(b'\n', 1)
        assert head in (None, first), f'{name}: header differs'
        out.append(data if head is None else rest)
        head = first
    return b''.join(out)


def reader(folder='.'):
    """csv.reader over all records in order; yields the header once."""
    return csv.reader(io.StringIO(joined_bytes(folder).decode('ascii'), newline=''))
