#!/bin/bash
source ../shared/guard.sh > cachehold.info
sha256sum -c --quiet cached.sha256
while read -r args; do echo "args $args"; timeout 90 ./cached $args; done < cachehold.in > cachehold.log
