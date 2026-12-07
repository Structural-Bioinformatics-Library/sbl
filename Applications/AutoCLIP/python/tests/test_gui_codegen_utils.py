import os
import sys
import pytest
import re
import time
from unittest.mock import patch

# Ensure the package root (Applications/AutoCLIP/python) is on sys.path
THIS_DIR = os.path.dirname(__file__)
PKG_ROOT = os.path.abspath(os.path.join(THIS_DIR, os.pardir))
if PKG_ROOT not in sys.path:
    sys.path.insert(0, PKG_ROOT)

from SBL.gui_codegen_utils import generate_unique_id, sanitize_name


class TestGenerateUniqueId:
    """Test suite for generate_unique_id function."""

    def test_generate_unique_id_format(self):
        """Test that generate_unique_id returns the expected format."""
        unique_id = generate_unique_id()
        
        # Should be in format "xxxxxx_yyyy" where x is 6 digits and y is 4 digits
        pattern = r'^\d{6}_\d{4}$'
        assert re.match(pattern, unique_id), f"ID '{unique_id}' doesn't match expected format"

    def test_generate_unique_id_uniqueness(self):
        """Test that generate_unique_id produces unique values."""
        ids = set()
        
        # Generate 100 IDs and ensure they're all unique
        for _ in range(100):
            unique_id = generate_unique_id()
            assert unique_id not in ids, f"Duplicate ID generated: {unique_id}"
            ids.add(unique_id)

    def test_generate_unique_id_contains_underscore(self):
        """Test that generate_unique_id always contains an underscore."""
        for _ in range(10):
            unique_id = generate_unique_id()
            assert '_' in unique_id, f"ID '{unique_id}' should contain an underscore"
            # Should have exactly one underscore
            assert unique_id.count('_') == 1, f"ID '{unique_id}' should have exactly one underscore"

    def test_generate_unique_id_parts_are_numeric(self):
        """Test that both parts of the ID are numeric."""
        unique_id = generate_unique_id()
        parts = unique_id.split('_')
        
        assert len(parts) == 2, f"ID '{unique_id}' should have exactly 2 parts"
        
        # First part should be 6 digits (timestamp modulo)
        assert parts[0].isdigit(), f"First part '{parts[0]}' should be numeric"
        assert len(parts[0]) == 6, f"First part '{parts[0]}' should be 6 digits"
        
        # Second part should be 4 digits (random)
        assert parts[1].isdigit(), f"Second part '{parts[1]}' should be numeric"
        assert len(parts[1]) == 4, f"Second part '{parts[1]}' should be 4 digits"

    def test_generate_unique_id_random_part_range(self):
        """Test that the random part is in the expected range."""
        for _ in range(20):
            unique_id = generate_unique_id()
            random_part = int(unique_id.split('_')[1])
            
            assert 1000 <= random_part <= 9999, f"Random part {random_part} should be between 1000-9999"

    @patch('time.time')
    def test_generate_unique_id_timestamp_component(self, mock_time):
        """Test that the timestamp component is calculated correctly."""
        # Mock time.time() to return a known value
        mock_time.return_value = 1234567.890123
        
        unique_id = generate_unique_id()
        timestamp_part = int(unique_id.split('_')[0])
        
        # Calculate expected timestamp: int(1234567.890123 * 1000000) % 1000000
        expected_timestamp = int(1234567890123) % 1000000
        assert timestamp_part == expected_timestamp

    @patch('time.time', return_value=0.012345)
    def test_generate_unique_id_zero_pads_timestamp_component(self, _mock_time):
        """Test that timestamp values shorter than six digits are zero-padded."""
        unique_id = generate_unique_id()

        assert unique_id.startswith('012345_')

    @patch('random.randint')
    def test_generate_unique_id_random_component(self, mock_randint):
        """Test that the random component uses the expected range."""
        mock_randint.return_value = 5678
        
        unique_id = generate_unique_id()
        random_part = int(unique_id.split('_')[1])
        
        assert random_part == 5678
        mock_randint.assert_called_once_with(1000, 9999)

    def test_generate_unique_id_different_calls(self):
        """Test that consecutive calls produce different IDs."""
        id1 = generate_unique_id()
        # Small delay to ensure different timestamp
        time.sleep(0.001)
        id2 = generate_unique_id()
        
        assert id1 != id2, "Consecutive calls should produce different IDs"


class TestSanitizeName:
    """Test suite for sanitize_name function."""

    def test_sanitize_name_basic_string(self):
        """Test sanitizing a basic valid string."""
        result = sanitize_name("valid_name")
        assert result == "valid_name"

    def test_sanitize_name_with_spaces(self):
        """Test sanitizing string with spaces."""
        result = sanitize_name("name with spaces")
        assert result == "name_with_spaces"

    def test_sanitize_name_with_dashes(self):
        """Test sanitizing string with dashes."""
        result = sanitize_name("name-with-dashes")
        assert result == "name_with_dashes"

    def test_sanitize_name_with_special_chars(self):
        """Test sanitizing string with various special characters."""
        result = sanitize_name("name@#$")
        assert result == "name___"

    def test_sanitize_name_starting_with_digit(self):
        """Test sanitizing string that starts with a digit."""
        result = sanitize_name("123name")
        assert result == "_123name"

    def test_sanitize_name_all_digits(self):
        """Test sanitizing string that is all digits."""
        result = sanitize_name("12345")
        assert result == "_12345"

    def test_sanitize_name_empty_string(self):
        """Test sanitizing empty string."""
        result = sanitize_name("")
        assert result == "group"  # Default fallback

    def test_sanitize_name_none_input(self):
        """Test sanitizing None input."""
        result = sanitize_name(None)
        assert result == "group"  # Default fallback

    def test_sanitize_name_whitespace_only(self):
        """Test sanitizing string with only whitespace."""
        result = sanitize_name("   ")
        assert result == "___"

    def test_sanitize_name_mixed_valid_invalid(self):
        """Test sanitizing string with mix of valid and invalid characters."""
        result = sanitize_name("valid_name123!@#")
        assert result == "valid_name123___"

    def test_sanitize_name_leading_underscore_preservation(self):
        """Test that existing leading underscores are preserved."""
        result = sanitize_name("_already_valid")
        assert result == "_already_valid"

    def test_sanitize_name_multiple_leading_digits(self):
        """Test string starting with multiple digits."""
        result = sanitize_name("999_bottles")
        assert result == "_999_bottles"

    def test_sanitize_name_only_non_word_chars(self):
        """Test string with only non-word characters."""
        result = sanitize_name("!@#$%^&*()")
        assert result == "__________"

    def test_sanitize_name_already_valid_identifier(self):
        """Test that already valid Python identifiers pass through unchanged."""
        valid_names = [
            "variable",
            "variable_name",
            "variableName",
            "_private_var",
            "__dunder__",
            "var123",
            "a",
            "A",
            "_",
        ]
        
        for name in valid_names:
            result = sanitize_name(name)
            assert result == name, f"Valid name '{name}' should remain unchanged"

    def test_sanitize_name_edge_cases(self):
        """Test various edge cases."""
        test_cases = [
            ("", "group"),  # Empty string
            ("    ", "____"),  # Only spaces
            ("123", "_123"),  # Only digits
            ("_123", "_123"),  # Already has leading underscore
            ("a", "a"),  # Single character
            ("_", "_"),  # Single underscore
            ("1", "_1"),  # Single digit
            ("variable-name", "variable_name"),  # Dash to underscore
            ("variable name", "variable_name"),  # Space to underscore
        ]
        
        for input_name, expected in test_cases:
            result = sanitize_name(input_name)
            assert result == expected, f"sanitize_name('{input_name}') should return '{expected}', got '{result}'"

    def test_sanitize_name_falsy_values(self):
        """Test that all falsy values return the default."""
        falsy_values = [None, "", 0, False, [], {}, set()]
        
        for falsy_value in falsy_values:
            result = sanitize_name(falsy_value)
            assert result == "group", f"Falsy value {falsy_value} should return 'group'"

    def test_sanitize_name_regex_pattern_explanation(self):
        """Test to document the regex pattern behavior."""
        # The pattern r"\W|^(?=\d)" means:
        # \W - any non-word character (not [a-zA-Z0-9_])
        # | - OR
        # ^(?=\d) - start of string followed by a digit (lookahead)
        
        test_cases = [
            ("word", "word"),  # No change
            ("word123", "word123"),  # No change
            ("word_123", "word_123"),  # No change
            ("word-123", "word_123"),  # Dash replaced
            ("word 123", "word_123"),  # Space replaced
            ("123word", "_123word"),  # Leading digit gets underscore
            ("_123word", "_123word"),  # Already has underscore
            ("word!", "word_"),  # Special char replaced
        ]
        
        for input_name, expected in test_cases:
            result = sanitize_name(input_name)
            assert result == expected, f"Pattern test failed for '{input_name}'"

    def test_sanitize_name_preserves_word_characters(self):
        """Test that word characters (letters, digits, underscores) are preserved."""
        result = sanitize_name("abcDEF123_xyz")
        assert result == "abcDEF123_xyz"

    def test_sanitize_name_real_world_examples(self):
        """Test with real-world examples that might appear in GUI generation."""
        test_cases = [
            ("--verbose", "__verbose"),
            ("output-file", "output_file"),
            ("input file", "input_file"),
            ("config.ini", "config_ini"),
            ("user@domain.com", "user_domain_com"),
            ("file/path/name", "file_path_name"),
            ("Class::method", "Class__method"),
            ("$VAR_NAME", "_VAR_NAME"),
            ("function()", "function__"),
            ("array[0]", "array_0_"),
        ]
        
        for input_name, expected in test_cases:
            result = sanitize_name(input_name)
            assert result == expected, f"Real-world test failed for '{input_name}'"


class TestIntegration:
    """Integration tests for both functions together."""

    def test_functions_work_independently(self):
        """Test that both functions can be used independently."""
        unique_id = generate_unique_id()
        sanitized = sanitize_name("test-name")
        
        assert isinstance(unique_id, str)
        assert isinstance(sanitized, str)
        assert unique_id != sanitized

    def test_combine_for_variable_names(self):
        """Test combining both functions for variable name generation."""
        base_name = "output-file"
        unique_suffix = generate_unique_id()
        
        # Create a variable name like "output_file_123456_7890"
        combined_name = f"{sanitize_name(base_name)}_{unique_suffix}"
        
        # Should be a valid Python identifier
        assert combined_name.replace('_', '').replace(unique_suffix, '').isalnum() or combined_name.startswith('_')
        assert '_' in combined_name
        assert not combined_name[0].isdigit()  # Shouldn't start with digit

    def test_module_imports(self):
        """Test that the module imports work correctly."""
        # This test verifies that the imports in the actual test file work
        from SBL.gui_codegen_utils import generate_unique_id, sanitize_name
        
        # Should be callable
        assert callable(generate_unique_id)
        assert callable(sanitize_name)
        
        # Should return expected types
        assert isinstance(generate_unique_id(), str)
        assert isinstance(sanitize_name("test"), str)
