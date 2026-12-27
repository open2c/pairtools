from pairtools.lib.stats import swap_levels_nested_dict


def test_flat_key_swap():
    assert swap_levels_nested_dict({"cis/total": 3}, 0, 1) == {"total/cis": 3}
    result = swap_levels_nested_dict({"a:b:c": 7}, 0, 2, sep=":")
    assert result == {"c:b:a": 7}
