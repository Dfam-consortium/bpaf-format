// One sequence per stdin line -> hex of its EXT_SEQUENCES entry.
use std::io::BufRead;
fn main() {
    for line in std::io::stdin().lock().lines() {
        let l = line.unwrap();
        let e = bpaf_format::encode_sequence(l.as_bytes()).unwrap();
        println!("{}", e.iter().map(|b| format!("{b:02x}")).collect::<String>());
    }
}
