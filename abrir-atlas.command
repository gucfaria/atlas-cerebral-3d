#!/bin/bash
# Abre o Atlas cerebral 3D no navegador, servido por http://localhost.
# Dê dois cliques no Finder. Para encerrar, feche esta janela do Terminal (ou Ctrl+C).
# (Abrir o index.html direto do disco não funciona: o navegador bloqueia fetch em file://.)

cd "$(dirname "$0")" || exit 1

# primeira porta livre a partir de 8000
PORTA=8000
while lsof -iTCP:"$PORTA" -sTCP:LISTEN >/dev/null 2>&1; do
  PORTA=$((PORTA + 1))
done
URL="http://localhost:$PORTA/index.html"

echo "Brain What? Atlas cerebral 3D em $URL"
echo "Feche esta janela ou aperte Ctrl+C para encerrar o servidor."
echo

# abre o navegador assim que o servidor responder
(
  for _ in $(seq 1 50); do
    curl -s -o /dev/null "$URL" && break
    sleep 0.1
  done
  open "$URL"
) &

exec python3 -m http.server "$PORTA" --bind 127.0.0.1
