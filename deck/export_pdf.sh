#!/bin/bash
# Export the deck to PDF with Microsoft PowerPoint (also proves the file opens cleanly).
D="$(cd "$(dirname "$0")" && pwd)"
osascript <<OSA
tell application "Microsoft PowerPoint"
  open POSIX file "$D/DentiFlow_results_deck.pptx"
  delay 3
  set p to active presentation
  save p in POSIX file "$D/DentiFlow_results_deck.pdf" as save as PDF
  close p saving no
end tell
OSA
