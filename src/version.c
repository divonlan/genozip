// ------------------------------------------------------------------
//   version.c
//   Copyright (C) 2022-2026 Genozip Limited. Patent pending.
//   Please see terms and conditions in the file LICENSE.txt
//
//   WARNING: Genozip is proprietary, not open source software. Modifying the source code is strictly prohibited,
//   under penalties specified in the license.

#include <pthread.h>
#include <errno.h>
#include <libgen.h>
#ifdef _WIN32
#include <windows.h>
#endif
#include "url.h"
#include "version.h"
#include "flags.h"
#include "arch.h"
#include "file.h"
#include "threads.h"

static Version latest_version = NO_VERSION;
static bool thread_running = false;
static pthread_t thread_id;
static StreamP version_check_stream = NULL;

// we are running in development - consider version to be next minor version
bool version_is_devel (void)
{
    StrText4K exe = arch_get_executable();
    return (strstr (exe.s, "divon/genozip") || strstr (exe.s, "divon\\genozip")) && 
            !strstr (exe.s, "releases") && !strstr (exe.s, "latest") && !strstr (exe.s, "windows");
}

Version code_version (void)
{
    return (Version){
        .major = (GENOZIP_CODE_VERSION[0]-'0') * 10 + (GENOZIP_CODE_VERSION[1]-'0'),
        .minor = atoi (strrchr (GENOZIP_CODE_VERSION, '.') + 1) + 
                 version_is_devel() //  In development - we are running one minor version higher than GENOZIP_CODE_VERSION: needed so VER2() works in PIZ
    };
}

Version file_version (void)
{
    return z_file ? z_file->genozip_ver : (Version){};
}

// takes a string "15.0.81" and returns (Version){15,81}. Or {0,0} is string is malformatted
Version str_to_version (rom version_str)
{
    str_split_ints (version_str, strlen (version_str), 3, '.', v, true); // minor version can be negative

    return (n_vs == 3 && vs[0] > 0 && vs[1] == 0 && vs[2] >= 0) 
        ? (Version){ vs[0], vs[2] } : (Version){};
}

StrText STRver (Version v)
{
    StrText s={};
    if (v.major && v.minor)
        snprintf (s.s, sizeof (s.s), "%u.0.%u", v.major, v.minor);
    else if (v.major)
        snprintf (s.s, sizeof (s.s), "%u", v.major);
    else
        strcpy (s.s, "N/A");
        
    return s;
}

StrText version_str (void)
{
    StrText s={};

    if (IS_ZIP || !z_file)  
        snprintf (s.s, sizeof (s.s), "version=%.16s", STRver(code_version()).s);
    
    else 
        snprintf (s.s, sizeof (s.s), "code_version=%.16s file_version=%.16s", STRver(code_version()).s, STRver(file_version()).s);

    return s;
}

rom genozip_update_msg (void)
{
    return "Please update Genozip to the latest version. " WEBSITE_INSTALLING;
}

// thread entry
extern Version version_fetch_latest (StreamP *url_stream);
static void *version_background_test_for_newer_do (void *unused)
{
    store_release (thread_running, (bool)true); // stamp our merge_num as the ones that set the word_index

    pthread_setcanceltype (PTHREAD_CANCEL_ASYNCHRONOUS, NULL); // thread can be canceled at any time

    latest_version = version_fetch_latest (&version_check_stream);

    if (VER_GE (code_version(), latest_version))
        latest_version = NO_VERSION; // no newer version (including if fetching failed)

    store_release (thread_running, (bool)false); 
    return NULL;
}

// tests for a newer version on github in a background threads, and sets "latest_version" global variable
void version_background_test_for_newer (void)
{
    if (flag.debug_upgrade
        ||
        (((IS_ZIP && !flag.test) || (IS_PIZ && flag.check_latest/*PIZ - test after compress of last file*/)) && // note: if genozip --test is used, flag.check_latest will be set in PIZ
         !flag.is_sanitize_thread &&        // sanitize_thread will complain about a leaked thread
         GENOZIP_CODE_VERSION[sizeof GENOZIP_CODE_VERSION-3] != '-' && // if current version ends with "-1" - its the next major release dev version - already the newest
         !flag.quiet && !flag.no_upgrade && // user didn't block the upgrade message (or all messages)
         isatty(0) && isatty(1) &&          // uprade message is useful only if genozip is run from the terminal
         !getenv (GENOZIP_TEST)))           // avoid useless traffic to server during dev 

        pthread_create (&thread_id, NULL, version_background_test_for_newer_do, NULL); // ignore errors
}

#ifndef _WIN32
static void my_system (rom command)
{
    #pragma GCC diagnostic push 
    #pragma GCC diagnostic ignored "-Wpragmas"         // avoid warning if "-Wuse-after-free" is not defined in this version of gcc
    #pragma GCC diagnostic ignored "-Wunused-result"   // avoid compiler warning due to not checking system() return value

    int ret = system (command);
    ASSERT (ret != -1, "Failed to create child process for: \"%s\": %s", command, strerror (ret));
    ASSERT (!ret, "command \"%s\" failed: status=%d", command, ret);

    #pragma GCC diagnostic pop
}
#endif

#if defined __linux__ || defined __APPLE__ 
static bool is_updatable (void)
{
    // check that executable is "genozip" (not genozip-debug or renamed to anything else). note: even in piz with --test, executable is "genozip"
    rom exe_base = basename (arch_get_executable().s); // note: basename might modify string
    if (strcmp (exe_base, "genozip"))
        return false; 

    // check that executable directory is writeable
    char *dir_name = dirname (arch_get_executable().s);
    if (access (dir_name, W_OK)) return false;

    return true;
}

static void udpate_do (void)
{
    // cd to /tmp
    rom save_cwd = getcwd (0, 0);
    ASSERT (save_cwd, "getcwd failed: %s", strerror (errno));

    ASSERT (!chdir ("/tmp"), "chdir(\"/tmp\") failed: %s", strerror (errno));

    my_system ("rm -f " TARBALL_NAME);

    // download: use wget if it exists, it is better than curl in flakey connections
    if (wget_available())
        my_system ("wget -q "  GITHUB_GENOZIP_TARBALL);
    else if (curl_available())
        my_system ("curl -sL " GITHUB_GENOZIP_TARBALL);
    else
        ABORT0 ("Neither wget nor curl are available"); // unexpected, since we used one of them when checking for an update

    // untar
    char cmd1[100 + STRLEN(TARBALL_NAME)];
    snprintf (cmd1, sizeof (cmd1), "env LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 tar xf %s", TARBALL_NAME);
    my_system (cmd1);

    // mv to destination 
    rom dir_name = dirname (arch_get_executable().s);
    int cmd2_size = strlen(dir_name) + 100; 
    char cmd2[cmd2_size];

    rom exe_names[] = { "genozip", "genounzip", "genocat", "genols" };
    for (int exe_i=0; exe_i < ARRAY_LEN(exe_names); exe_i++) {    
        // note: mv better than cp because it preserves the hard links ; mv better than rename because it works across filesystems
        snprintf (cmd2, cmd2_size, "mv " TARBALL_DIRNAME "/%s %s", exe_names[exe_i], dir_name);
        my_system (cmd2);
    }

    // cleanup
    snprintf (cmd1, sizeof (cmd1), "rm -Rf " TARBALL_DIRNAME " %s", TARBALL_NAME); 
    my_system (cmd1);

    // revert current directory
    ASSERT (!chdir (save_cwd), "chdir(\"%s\") failed: %s", save_cwd, strerror (errno));
    FREE (save_cwd);

    iprint0 ("Genozip has been updated.\n");
}

#elif defined _WIN32
// static bool is_updatable (void)
// {
//     // check that executable is "genozip.exe" (not genozip-debug.exe or renamed to anything else). note: even in piz with --test, executable is "genozip.exe"
//     rom exe_base = basename (arch_get_executable().s); // note: basename might modify string
//     if (strcmp (exe_base, "genozip.exe"))
//         return false; 

//     return true;
// }

// static void udpate_do (void)
// {
//     rom dir_name = dirname (arch_get_executable().s);
//     int dir_name_len = strlen (dir_name);

//     char src[dir_name_len + 100], dst[dir_name_len + 100], old[dir_name_len + 100];

//     sprintf (src, "%s/genozip.exe", dir_name);
//     sprintf (old, "%s/genozip-old.exe", dir_name); // cannot delete running executable
//     DeleteFile (old); // perhaps from previous upgrade - ignore errors
    
//     ASSERT (MoveFile (src, old), "Failed to MoveFile %s to %s: %s", src, old, str_win_error());

//     // DOESNT WORK: any attempt to create an exe file - either by downloading it, or by downloading
//     // to another extension and then CopyFile or MoveFile to an .exe - no error is returned, but exe is not created.
//     sprintf (dst, "%s/%s", dir_name, WINDOWS_UPDATE_NAME);
//     DeleteFile (dst); 
//     ASSERT (URLDownloadToFile (NULL, GITHUB_WINDOWS_UPDATE, dst, 0, NULL) == S_OK,
//             "Failed to download %s", GITHUB_WINDOWS_UPDATE);

//     ASSERT (MoveFile (dst, src), "Failed to MoveFile %s to %s: %s", dst, src, str_win_error());

//     sprintf (dst, "%s/LICENSE.txt", dir_name);
//     ASSERT (URLDownloadToFile (NULL, GITHUB_LICENSE_TXT, dst, 0, NULL) == S_OK,
//             "Failed to download %s", GITHUB_LICENSE_TXT);

//     rom exe_names[] = { "genounzip", "genocat", "genols" };
//     for (int exe_i=0; exe_i < ARRAY_LEN (exe_names); exe_i++) {
//         // rename current file to -old
//         sprintf (old, "%s/%s-old.exe", dir_name, exe_names[exe_i]); // cannot delete running executable
//         DeleteFile (old); // perhaps from previous upgrade - ignore errors
//         ASSERT (MoveFile (src, old), "Failed to MoveFile %s to %s: %s", src, old, str_win_error());
        
//         sprintf (dst, "%s/genounzip.exe", dir_name);
//         ASSERT (CopyFile (src, dst, false), "Failed to CopyFile %s to %s: %s", src, dst, str_win_error());
//     }    

//     iprint0 ("Genozip has been updated.\n");
// }
#endif

void version_print_notice_if_has_newer (void)
{
    // case: Genozip finished its work while thread is still running - cancel it
    if (load_acquire (thread_running)) {
        pthread_cancel_safe (thread_id);
        PTHREAD_JOIN (thread_id, "version_background_test_for_newer_do"); // wait for cancelation to complete

        if (flag.debug_upgrade)
            iprint0 ("debug-upgrade: upgrade thread canceled\n");

        __atomic_thread_fence (__ATOMIC_ACQUIRE); // make sure version_check_stream is updated      
        
        if (version_check_stream) {
            // leak the pipe - it's state might be corrupted as we abruptly terminated the thread using it (which might cause fclose to fail on Linux, and hang on Windows)  
            stream_leak_pipe (version_check_stream);

            stream_close (&version_check_stream, STREAM_KILL_PROCESS);
        }
    }
    
    // case: thread completed, and there is a new version
    else if (latest_version.major) {
        if (flag.debug_upgrade)
            iprint0 ("debug-upgrade: upgrade thread completed\n");

        iprintf ("\nA newer & better version of Genozip is available - version %s. You are currently running version %s. "_TIP"Silence with --no-upgrade.\n", 
                 STRver (latest_version).s, STRver(code_version()).s);

        if (is_info_stream_terminal) {
#ifdef _WIN32
            if (dist_is_installforge()) 
                iprintf ("You can install the latest version from here: %s\n", GITHUB_WINDOWS_INSTALLER);
            
            //xxx if (dist_is_ms_store()) 
            //     iprintf ("You can install the latest version from here: %s\n", GITHUB_WINDOWS_INSTALLER);
#else
            if (dist_is_conda() &&
                str_query_user_yn ("Do you want to update Genozip now?", QDEF_YES))
                my_system ("conda update genozip");

            else if (!dist_is_conda() && // anything but conda. note: distribution names are defined in the Makefile
                is_updatable() &&                      
                str_query_user_yn ("Do you want to update Genozip now?", QDEF_YES)) 
                udpate_do();
#endif

            else 
                iprintf ("Installation instructions: %s\n", WEBSITE_INSTALLING);
        }
        flag.no_tip = true; // printed - no more tips
    }
}

