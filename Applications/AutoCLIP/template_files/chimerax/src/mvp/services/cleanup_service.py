"""Cleanup service for ChimeraX plugin."""

from __future__ import annotations
from pathlib import Path


class CleanupService:
    def __init__(self):
        self.cleanup_patterns = ['*.pdb', '*.json', 'tmp_*']

    def clean_directory(self, directory: Path, patterns: list[str] = None) -> list[str]:
        """Clean files matching patterns from directory."""
        if patterns is None:
            patterns = self.cleanup_patterns
        
        cleaned_files = []
        try:
            for pattern in patterns:
                for file_path in directory.glob(pattern):
                    if file_path.is_file():
                        try:
                            file_path.unlink()
                            cleaned_files.append(str(file_path))
                        except Exception as e:
                            print(f'Failed to delete {file_path}: {e}')
        except Exception as e:
            print(f'Cleanup error in {directory}: {e}')
        
        return cleaned_files

    def clean_current_directory(self) -> list[str]:
        """Clean the current working directory."""
        return self.clean_directory(Path.cwd())

    def safe_clean_dir(self, directory: Path, extensions: list[str]) -> list[str]:
        """Safely clean files with specific extensions from directory."""
        cleaned_files = []
        if not directory.exists():
            return cleaned_files
        
        try:
            for ext in extensions:
                # Handle both *.ext and .ext patterns
                pattern = ext if ext.startswith('*') else f'*{ext}'
                for file_path in directory.glob(pattern):
                    if file_path.is_file():
                        # Case-insensitive extension matching
                        if any(file_path.suffix.lower() == e.lower().lstrip('*') for e in extensions):
                            try:
                                file_path.unlink()
                                cleaned_files.append(str(file_path))
                            except Exception as e:
                                print(f'Failed to delete {file_path}: {e}')
        except Exception as e:
            print(f'Safe cleanup error in {directory}: {e}')
        
        return cleaned_files
