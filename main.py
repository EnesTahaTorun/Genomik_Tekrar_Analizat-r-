import sys
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from gui_main import GenomicAnalyzerApp

def main():
    app = GenomicAnalyzerApp()
    app.mainloop()

if __name__ == "__main__":
    main()
