//! Iteration order of a CPython 2.7 `dict` keyed by byte strings.
//!
//! Upstream MISO ran on Python 2.7 and fed reads to the sampler in the order of
//! a dict keyed by read name. To stay byte-identical we reproduce that order:
//! CPython 2.7's string hash (64-bit build, no hash randomization) plus the
//! open-addressing table of Objects/dictobject.c (probe sequence, resize rule).
//! Mirrors `misopy/py2compat.py`, which is the readable reference.

const MINSIZE: usize = 8;
const PERTURB_SHIFT: u32 = 5;

/// `hash(str)` of CPython 2.7 (Objects/stringobject.c:string_hash), as u64.
pub fn py2_str_hash(s: &[u8]) -> u64 {
    if s.is_empty() {
        return 0;
    }
    let mut x: u64 = (s[0] as u64) << 7;
    for &b in s {
        x = 1000003u64.wrapping_mul(x) ^ (b as u64);
    }
    x ^= s.len() as u64;
    if x == u64::MAX {
        x = u64::MAX - 1; // -1 is reserved for errors
    }
    x
}

/// Put `key` (an index into the key list) in the first free slot of its probe sequence.
fn probe_insert(table: &mut [Option<usize>], key: usize, hash: u64) {
    let mask = (table.len() - 1) as u64;
    let mut i = hash & mask;
    if table[i as usize].is_none() {
        table[i as usize] = Some(key);
        return;
    }
    let mut perturb = hash;
    loop {
        i = (i << 2).wrapping_add(i).wrapping_add(perturb).wrapping_add(1);
        let slot = (i & mask) as usize;
        if table[slot].is_none() {
            table[slot] = Some(key);
            return;
        }
        perturb >>= PERTURB_SHIFT;
    }
}

/// Indices of the *distinct* `keys`, in the order a Python 2.7 dict built by
/// inserting them one by one would iterate. Repeated keys keep their first
/// insertion. Later deletions do not move other keys, so the order of any
/// surviving subset is this order filtered.
pub fn py2_dict_order<K: AsRef<[u8]>>(keys: &[K]) -> Vec<usize> {
    use std::collections::HashSet;
    let mut seen: HashSet<&[u8]> = HashSet::with_capacity(keys.len());
    let mut hashes: Vec<u64> = vec![0; keys.len()];
    let mut table: Vec<Option<usize>> = vec![None; MINSIZE];
    let mut used = 0usize;
    for (k, key) in keys.iter().enumerate() {
        let bytes = key.as_ref();
        if !seen.insert(bytes) {
            continue;
        }
        let h = py2_str_hash(bytes);
        hashes[k] = h;
        probe_insert(&mut table, k, h);
        used += 1;
        // PyDict_SetItem resizes when fill*3 >= (mask+1)*2 (no dummies here).
        if used * 3 >= table.len() * 2 {
            let minused = if used > 50000 { 2 } else { 4 } * used;
            let mut new_size = MINSIZE;
            while new_size <= minused {
                new_size <<= 1;
            }
            let mut new_table = vec![None; new_size];
            for old in table.iter().flatten() {
                probe_insert(&mut new_table, *old, hashes[*old]);
            }
            table = new_table;
        }
    }
    table.into_iter().flatten().collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hash_matches_python2() {
        // Values printed by CPython 2.7 (x86_64): hash('HWI-ST0787:100:C02F9ACXX:1:1103:13567:41175')
        let h = py2_str_hash(b"HWI-ST0787:100:C02F9ACXX:1:1103:13567:41175") as i64;
        assert_eq!(h, -4018170412819895990);
        assert_eq!(py2_str_hash(b""), 0);
    }

    #[test]
    fn order_matches_python2() {
        // Python 2.7: d = {}; for k in ['a','bb','HWI-1','x'*30]: d[k]=1; d.keys()
        let keys = ["a", "bb", "HWI-1", "xxxxxxxxxxxxxxxxxxxxxxxxxxxxxx"];
        let order: Vec<&str> = py2_dict_order(&keys).into_iter().map(|i| keys[i]).collect();
        assert_eq!(order, vec!["a", "xxxxxxxxxxxxxxxxxxxxxxxxxxxxxx", "bb", "HWI-1"]);
    }

    #[test]
    fn duplicates_keep_first_insertion() {
        let keys = ["b", "a", "b"];
        let order = py2_dict_order(&keys);
        assert_eq!(order.len(), 2);
        assert!(order.contains(&0) && order.contains(&1));
    }
}
