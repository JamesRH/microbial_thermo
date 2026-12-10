"""Put figures into an ipywidgets ``Output`` without capturing them.

The usual way to redraw a figure under a slider is

.. code-block:: python

    with output:
        output.clear_output(wait=True)
        plt.show()

That pattern sends the figure on a round trip. The kernel tells the front end
to redirect the next outputs into the widget, and the front end stores them in
the widget's state. Under nbclient (``jupyter nbconvert --execute``, the
notebook tests, the commit hook) storing them means sending the whole PNG
back to the kernel as a ``comm_msg`` on the shell channel while the cell is
still running. With ipykernel 7 that message is occasionally never handled,
and the next cell's ``execute_request`` waits behind it with the kernel idle,
until nbclient times out. ``NOTES.md`` has the traces.

:func:`show_in_output` takes the shorter route. It formats each object in the
kernel, exactly as ``display()`` would, and assigns the result to the widget's
``outputs`` trait. The state then travels one way, kernel to front end, and
nothing comes back.
"""

from __future__ import annotations


def show_in_output(output, *objects) -> None:
    """Make ``output`` show ``objects``, replacing whatever it showed before.

    Each object is formatted the way ``display()`` would format it, so a
    matplotlib figure arrives as the inline backend's PNG. The replacement is
    a single assignment, so there is no blank frame between the old figure and
    the new one. Closing the figures is left to the caller.
    """
    from IPython import get_ipython
    from IPython.core.formatters import DisplayFormatter

    shell = get_ipython()
    formatter = shell.display_formatter if shell is not None else DisplayFormatter()
    records = []
    for item in objects:
        data, metadata = formatter.format(item)
        records.append({"output_type": "display_data", "data": data, "metadata": metadata})
    output.outputs = tuple(records)
