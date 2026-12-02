from types import SimpleNamespace as NS

from kinbot import bimol


def test_export_keeps_both_isomer_geometries(tmp_path):
    # An isomerization of the adduct has product bonding in both directions.
    for direction in ('forward', 'reverse'):
        path = tmp_path / f'irc_{direction}'
        path.mkdir()
        (path / 'endpoint.xyz').write_text(direction)
    target = tmp_path / 'export'
    saddle_dir = target / 'l0_ts_pair'
    saddle_dir.mkdir(parents=True)
    (saddle_dir / 'product.xyz').write_text('old reverse copy')
    validation = dict(endpoints=[dict(state='product', direction=direction)
                                 for direction in ('reverse', 'forward')])
    candidate = dict(geometry=[[0., 0., 0.]], directory=str(tmp_path))
    rep = dict(cluster_id='pair', candidate=candidate, validation=validation,
               validation_directory=tmp_path, reaction=NS(instance=[], instance_name='pair'),
               members=[])
    bimol.export_validated_l0(NS(atom=['H']), [rep], target, append=True)
    assert (saddle_dir / 'product_1.xyz').read_text() == 'forward'
    assert (saddle_dir / 'product_2.xyz').read_text() == 'reverse'
    assert not (saddle_dir / 'product.xyz').exists()

    # Old exports can retain the validation coordinates after worker cleanup.
    from ase.io import read
    for i, item in enumerate(validation['endpoints']):
        item['geometry_angstrom'] = [[float(i), 0., 0.]]
        (tmp_path / ('irc_' + item['direction']) / 'endpoint.xyz').unlink()
    bimol.export_validated_l0(NS(atom=['H']), [rep], target, append=True)
    assert read(saddle_dir / 'product_1.xyz').positions[0, 0] == 1.
    assert read(saddle_dir / 'product_2.xyz').positions[0, 0] == 0.
