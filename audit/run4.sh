#!/bin/bash
set -euo pipefail
d="$(cd "${1:?certificate directory}" && pwd)"
t="$(mktemp -d)"
trap 'rm -f "$t/copy.cpp" "$t/keys"; rmdir "$t"' EXIT
sed 's/^int main(int argc,char\*\*argv)/int original_entry(int argc,char**argv)/' "$d/verify.cpp" > "$t/copy.cpp"
g++ -I "$d" -I "$t" -O3 -std=c++20 -mbmi2 -mpopcnt keys4.cpp -o "$t/keys"
"$t/keys" "$d/coef.txt"
