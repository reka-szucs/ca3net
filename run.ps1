for ($i = 20; $i -le 200; $i += 20) {
    $env:RUN_SECONDS = $i
    & python "scripts/stdp copy.py"
}