import sys


def main():
    if sys.version_info < (3, 10):
        print("Python 3.10 or later is required.")
        return 2
    try:
        from nabp.grid_gui import launch

        launch()
    except ImportError as exc:
        print("Install Python with Tcl/Tk and IDLE enabled.")
        print(exc)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
