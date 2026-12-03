#!/bin/bash

export PYTHONPATH="`pwd`/:`pwd`/doc/:$PYTHONPATH"
echo ""
echo "PYTHONPATH=$PYTHONPATH"
echo ""

pushd doc && make html && make latexpdf
popd


PYTHON=${PYTHON:-python3}
PYLINT=`which pylint`

if ! $PYTHON -m pytest --version > /dev/null 2>&1 ; then
    echo "Cannot find pytest for $PYTHON (pip install pytest pytest-cov)";
else
    $PYTHON -m pytest --doctest-modules \
                      --cov=etrsitrs \
                      --cov-report=term \
                      --cov-report=html:coverage \
                      -x "$@" etrsitrs tests
fi

if [[ -f "$PYLINT" ]] ; then
    $PYLINT --reports=n --variable-rgx='[a-z_][a-z0-9_]{1,30}$' --disable=R0801 ./etrsitrs
fi
