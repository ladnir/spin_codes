#!/bin/bash
source ../shared/guard.sh > "$1.info"
sha256sum -c --quiet build.sha256
while read -r seed kind passes reps groups;do
    echo "args $seed $kind $passes $reps $groups"
    timeout 90 ./wide "$seed" "$kind" "$passes" "$reps" "$groups"
done < "$1.in" > "$1.log"
tail -1 "$1.log"
