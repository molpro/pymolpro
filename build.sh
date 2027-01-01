# This script will install pymolpro

python -m pip install ".[docs,test]"
python -m pip install --no-deps --force-reinstall --verbose .

