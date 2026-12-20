#!/bin/bash
# Download the CUBA library tarball into this directory.
# Asks first when run from a terminal. Downloads without asking when given -y,
# when CUBA_DOWNLOAD=yes is set, or when stdin is not a terminal (scripts, CI).

url=https://feynarts.de/cuba/Cuba-4.2.2.tar.gz

download() {
    wget "$url"
    exit $?
}

if [ "${1:-}" = "-y" ] || [ "${CUBA_DOWNLOAD:-}" = "yes" ] || [ ! -t 0 ]; then
    download
fi

echo "Do you wish to download the CUBA library?"
select yn in "Yes" "No"; do
    case $yn in
        Yes ) download;;
        No ) echo "Please download CUBA from https://feynarts.de/cuba"; echo "Install it manually or place the tar.gz file in the cuba directory"; exit 1;;
    esac
done
