# Documentation Standards

High-quality documentation is a signature of the **MolSysSuite**. ElastNetMT follows the **NumPy Style** for all Python docstrings.

## Docstring Structure

All public methods must follow this template:

```python
def my_method(arg1, arg2=None):
    """
    Brief one-sentence description.

    Detailed explanation of the algorithm, assumptions, or physical 
    context. Link to theoretical foundations if needed.

    Parameters
    ----------
    arg1 : type
        Description of arg1.
    arg2 : type, optional
        Description of arg2. (Default: None).

    Returns
    -------
    type
        Description of the return value.

    Examples
    --------
    >>> model = GNM('protein.pdb')
    >>> model.my_method(val)
    
    See Also
    --------
    other_method : Related functionality.
    """
    pass
```

## Diagrams and Math

- **Mermaid:** Use Mermaid blocks (```mermaid) for architecture and workflows.
- **LaTeX:** Use double dollar signs ($$) for mathematical equations.
- **MyST-NB:** Notebooks for user tutorials should be executable and use MyST markdown for a clean build.

## From a research check to a user example

Use the [examples catalogue](examples.md) to connect three kinds of material.

- A tutorial teaches the idea in context. Start with the user's question
  and work from molecular inputs to interpretation.
- A [Cookbook recipe](../docs/contents/user/cookbook/index.md) answers a
  single practical question with local inputs, a small calculation and an
  assertion. Keep it executable in a temporary working directory.
- A [validation record](validation/README.md) preserves the protocol,
  assumptions, scripts, input provenance, checks, outcomes and credits.
  Keep study-specific code and unpublished methods in the source checkout.

For example, follow [the ANM tutorial](../docs/contents/user/models/anm/Test_ANM.ipynb),
[the direction recipe](../docs/contents/user/cookbook/local_direction.ipynb)
and [the NH-R5 study](validation/2026-12-27-amide-direction.md).
Use the [catalogue checks](../tests/documentation/test_example_catalogue.py)
and [strict notebook build](../docs/README.md) when adding examples.

## Internal Docstrings
Private methods (prefixed with `_`) should also be documented, but in a simpler format, focusing on developer intent rather than user guidance.
