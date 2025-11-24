# TSky - CLI  Skyglobe

## Installation
**TSky** requires the `ncurses` library to compile. Run `make build`.

## Usage
Command line arguments can be viewed with `man -l tsky.6`.

**TSky** occupies the entire terminal screen for its output and can be controlled via a set
 of keybinds.

|Key|Function|
|-|-|
|arrows|rotate the camera's center|
|-/=|rotate the camera around its center|
|f|find and highlight a star by name|
|t|find and highlight an asterism by name|
|c|display a constellation|
|g|show/hide grid|
|x|clear all highlights|
|a|automatically highlight current center constellation|
|space|toggle rotate the camera automatically|
|i|toggle show the information bar at bottom|
|r|reset camera to initial position|
|q|exit program|
|h|show keybinds in the information bar|

## Sources
**TSky** displays stars with an apparent magnitude of at least 8.5, as well as a collection of well-known nebulae and deep-space objects. Data is provided by:

