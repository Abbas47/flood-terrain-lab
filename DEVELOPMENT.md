# Development notes

This is separate from the software I worked on at previous employers.

The demo terrain is simulated. The Logan River example checks delineation on a real DEM, and the runoff
example compares curve numbers with observed storms.

Still to do: test delineation and runoff together on one catchment, try breaching instead of filling,
and set pass/fail limits for real projects.

To work on it, install with `python -m pip install -e '.[dev]'` and run `python -m pytest -q`.
`python -m flood_lab --help` lists the commands. Each run needs a new output folder.

There is a Dockerfile, but I have not built or run the container yet.
The code is MIT. Data and model weights from others keep their own licences.
