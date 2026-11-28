// corresponding to relative string value of 0
// MUST be only function in first file linked: __FUNCTION__ > ANCHOR for all functions
// - No guarantee of function being first if there are multiple functions in file
// - Not first if static string instead of __FUNCTION__
// - Confirmed on gcc Linux, mingw Windows and Clang Mac
const char *ANCHOR;

void to_see_string_print__ANCHOR_plus_ר (void) // function name gets set in ANCHOR, providing visible instructions in a debugger session
{
    ANCHOR = __FUNCTION__;
}
