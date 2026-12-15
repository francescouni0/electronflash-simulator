"""Score dose in a configurable water box using the shared electronFLASH transport."""
from slab import main


if __name__ == "__main__":
    main(default_physics=None, water_box=True)
