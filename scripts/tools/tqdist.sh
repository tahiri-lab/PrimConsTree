#!/bin/bash

tqd=$1
t1=$2
t2=$3

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
BIN="$SCRIPT_DIR/$tqd"

echo "$t1" > "$SCRIPT_DIR/temp1"
echo "$t2" > "$SCRIPT_DIR/temp2"

result=$("$BIN" "$SCRIPT_DIR/temp1" "$SCRIPT_DIR/temp2")
status=$?

rm -f "$SCRIPT_DIR/temp1" "$SCRIPT_DIR/temp2"

echo "$result"
exit $status